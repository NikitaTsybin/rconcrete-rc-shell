//! Production orchestration for one metre of shell. Each solve owns its cache.
use crate::rows::{allocate_capped, apply_background, totals, with_crack_cache, RowStudy};
use crate::*;

const LOCAL: &[f64] = &[5., 4., 2., 1., 0.5, 0.2, 0.1];
const WIDE: &[f64] = &[0., 7., 3., 1.5, 0.7, 0.35, 0.15, 0.06];
const RESTART: &[f64] = &[4., 2., 1., 0.5, 0.2, 0.08];
fn sum(r: &RowLayout) -> f64 {
    totals(r).iter().sum()
}
fn nonzero(f: Forces) -> bool {
    f.n != [0.; 3] || f.m != [0.; 3]
}

struct Plan<'a> {
    shell: &'a Shell,
    limits: &'a RowLayout,
    background: [Option<Background>; 4],
    method: DesignMethod,
    uls: Vec<Demand>,
    sls: Vec<Demand>,
}
impl Plan<'_> {
    fn make(&self, a: [f64; 4]) -> Option<RowLayout> {
        for (i, &area) in a.iter().enumerate() {
            if area > self.limits[i].iter().map(|b| b.area_cm2).sum::<f64>() + 1e-8
                || area > self.shell.settings.maximum_area(self.shell.thickness_mm) + 1e-8
            {
                return None;
            }
        }
        let amounts = std::array::from_fn(|i| {
            if let Some(bg) = self.background[i] {
                if a[i] <= bg.area_cm2 + 1e-10 {
                    return (bg.area_cm2 * 100.).floor() as u32;
                }
            }
            (a[i] * 100. + 1e-8).floor() as u32
        });
        let mut rows = allocate_capped(
            self.limits,
            amounts,
            self.shell.settings.maximum_area(self.shell.thickness_mm),
        );
        apply_background(&mut rows, self.background);
        Some(rows)
    }

    fn accepts(&self, rows: &RowLayout) -> Result<bool, String> {
        let rule = match self.method {
            DesignMethod::Classic => Some(WoodRule::Classic),
            DesignMethod::Variable | DesignMethod::Combined => Some(WoodRule::Variable),
            DesignMethod::Angular => None,
        };
        if let Some(rule) = rule {
            if self
                .shell
                .wood_limit(&self.uls, rows, rule)?
                .is_some_and(|x| !x.passed())
            {
                return Ok(false);
            }
        }
        if matches!(self.method, DesignMethod::Angular | DesignMethod::Combined) {
            return self.shell.angular_check(&self.uls, rows);
        }
        Ok(true)
    }
    fn improve(
        &self,
        rows: &RowLayout,
        start: &RowLayout,
        radii: &[f64],
        restart: bool,
    ) -> Option<RowLayout> {
        let proposal = table::during_search(|| {
            self.shell
                .joint_pass(&self.uls, self.limits, self.background, start, radii)
        })
        .ok()?;
        if sum(&proposal) >= sum(start) - 0.0099
            || sum(&proposal) >= sum(rows) - 0.0099
            || !self.accepts(&proposal).ok()?
        {
            return None;
        }
        if restart
            && self
                .shell
                .integer_strength_failure(&self.uls, &proposal)
                .ok()?
                .is_some()
        {
            return None;
        }
        Some(proposal)
    }
    fn strength(&self) -> Result<RowLayout, String> {
        let rows = self.propose_strength()?;
        if matches!(self.method, DesignMethod::Angular | DesignMethod::Combined)
            && self
                .shell
                .integer_strength_failure(&self.uls, &rows)?
                .is_some()
        {
            // Repeat without screening. In this path each accepted ULS trial
            // must also pass the full angle grid, including the missed peak.
            let mut best = self.shell.initial_strength(
                &self.uls,
                self.limits,
                self.background,
                self.method,
            )?;
            self.repair_direction(totals(&rows), &mut best);
            return Ok(best);
        }
        Ok(rows)
    }

    // Keep an inexpensive near-miss. Try the smallest extra area in each
    // free group, always checking the actual layout and all final angles.
    fn repair_direction(&self, seed: [f64; 4], best: &mut RowLayout) {
        let valid = |a| {
            let r = self.make(a)?;
            (self.accepts(&r).ok()?
                && self
                    .shell
                    .integer_strength_failure(&self.uls, &r)
                    .ok()?
                    .is_none())
            .then_some(r)
        };
        for i in 0..4 {
            let budget = sum(best) - seed.iter().sum::<f64>();
            let max = self.limits[i]
                .iter()
                .map(|b| b.area_cm2)
                .sum::<f64>()
                .min(self.shell.settings.maximum_area(self.shell.thickness_mm));
            let start = (100. * seed[i] + 1e-8).floor() as u32;
            let cap = ((seed[i] + budget - 1e-8).min(max) * 100.).floor() as u32;
            if cap <= start {
                continue;
            }
            let test = |units: u32| {
                let mut a = seed;
                a[i] = units as f64 / 100.;
                valid(a)
            };
            let (mut lo, mut hi) = (start, cap);
            let Some(mut found) = test(hi) else {
                continue;
            };
            while hi - lo > 1 {
                let mid = lo + (hi - lo) / 2;
                if let Some(v) = test(mid) {
                    hi = mid;
                    found = v;
                } else {
                    lo = mid;
                }
            }
            if sum(&found) < sum(best) - 1e-8 {
                *best = found;
            }
        }
    }

    fn propose_strength(&self) -> Result<RowLayout, String> {
        let solve = || {
            self.shell
                .initial_strength(&self.uls, self.limits, self.background, self.method)
        };
        let mut rows = match table::during_search(solve) {
            Ok(r) if self.accepts(&r).unwrap_or(false) => r,
            _ => solve().map_err(|e| {
                format!(
                    "{e} при пределе {} см²/м",
                    self.shell.settings.maximum_area(self.shell.thickness_mm)
                )
            })?,
        };
        if !self.accepts(&rows)? {
            return Err("Проверка прочности исходной раскладки не пройдена".into());
        }
        if self.method != DesignMethod::Combined {
            return Ok(rows);
        }
        for radii in [&[0.][..], LOCAL, WIDE] {
            if let Some(next) = self.improve(&rows, &rows, radii, false) {
                rows = next;
            }
        }
        // Feasible regions can be disconnected. Test different allocations
        // between faces and directions, using only this section's actions.
        let a = totals(&rows);
        let min = self.shell.thickness_mm * self.shell.settings.minimum_percent / 10.;
        if a.iter().all(|&v| v <= min + 1e-8) {
            return Ok(rows);
        }
        let mut starts = Vec::new();
        for (weights, offset) in [
            ([1.; 4], 1.5),
            ([1.25, 1.25, 0.78, 0.78], 0.65),
            ([0.78, 0.78, 1.25, 1.25], 0.65),
            ([1.07, 1.07, 0.42, 1.04], 0.4),
            ([1.07, 1.07, 1.04, 0.42], 0.4),
            ([1.04, 0.42, 1.07, 1.07], 0.4),
            ([0.42, 1.04, 1.07, 1.07], 0.4),
        ] {
            starts.push(std::array::from_fn(|i| a[i] * weights[i] + offset));
        }
        starts.push([sum(&rows) / 4. * 1.08; 4]);
        for start in starts {
            // Round the original value directly at the decimal boundary.
            // Multiplication by 100 can accidentally create a binary tie.
            let Some(seed) =
                self.make(start.map(|v| format!("{v:.2}").parse::<f64>().unwrap_or(v).max(min)))
            else {
                continue;
            };
            if let Some(next) = self.improve(&rows, &seed, RESTART, true) {
                rows = next;
            }
        }
        Ok(rows)
    }
    fn service(&self, base: &RowLayout) -> Result<(RowLayout, Verification), String> {
        let (rows, v) = self.greedy_service(base)?;
        let added = totals(&rows)
            .into_iter()
            .zip(totals(base))
            .filter(|(after, before)| after - before > 1e-8)
            .count();
        // Revisit competing allocations only when several groups grew.
        if added < 2 {
            return Ok((rows, v));
        }
        let alternative = v
            .cracks
            .as_ref()
            .ok()
            .and_then(|c| c.critical)
            .and_then(|k| {
                self.shell
                    .face_topup(&self.sls, self.limits, self.background, base, &rows, k)
            });
        if let Some((p, report)) = alternative {
            if sum(&p) < sum(&rows) - 1e-8
                && Self::above(base, &p)
                && self.accepts(&p).unwrap_or(false)
                && (!matches!(self.method, DesignMethod::Angular | DesignMethod::Combined)
                    || matches!(self.shell.integer_strength_failure(&self.uls, &p), Ok(None)))
            {
                return Ok((p, report));
            }
        }
        Ok((rows, v))
    }
    fn greedy_service(&self, base: &RowLayout) -> Result<(RowLayout, Verification), String> {
        let check = |rows: &RowLayout| {
            self.shell
                .check_rows(&self.sls, rows)
                .ok()
                .filter(Verification::passed)
        };
        if let Some(report) = check(base) {
            return Ok((base.clone(), report));
        }
        let a = totals(base);
        let study = RowStudy {
            joint: true,
            strength_seed: Some(a),
            ..Default::default()
        };
        let candidate = self
            .shell
            .design_rows_refined(&self.sls, self.limits, self.background, study)
            .map(|r| r.rows)
            .or_else(|_| {
                self.shell
                    .wood_service_recovery(&self.sls, self.limits, self.background, a)
            });
        let current = match candidate {
            Ok(rows) if Self::above(base, &rows) => {
                if let Some(report) = check(&rows).filter(|_| self.accepts(&rows).unwrap_or(false))
                {
                    return Ok((rows, report));
                }
                totals(&rows)
            }
            _ => a,
        };
        // Recover a verified upper bound when the active directional fit stalls.
        let (mut lo, mut hi) = (0., 0.002);
        let mut best = None;
        for _ in 0..28 {
            let next = current.map(|v| v + (hi * 100. * v).ceil() / 100.);
            let Some(rows) = self.make(next) else {
                if hi - lo < 0.0001 {
                    break;
                }
                hi = (lo + hi) * 0.5;
                continue;
            };
            if let Some(report) = check(&rows)
                .filter(|_| Self::above(base, &rows) && self.accepts(&rows).unwrap_or(false))
            {
                best = Some((hi, (rows, report)));
            } else {
                lo = hi;
            }
            if let Some((b, _)) = &best {
                if b - lo < 0.0001 {
                    break;
                }
                hi = (lo + b) * 0.5;
            } else {
                hi *= 2.;
                if hi > 10. {
                    break;
                }
            }
        }
        best.map(|(_, r)| r).ok_or_else(|| {
            "Не удалось подтвердить прочность и раскрытие трещин в заданных пределах".into()
        })
    }
    fn above(base: &RowLayout, rows: &RowLayout) -> bool {
        Shell::require_strength_rows(base, rows).is_ok()
    }
}

impl Shell {
    /// Select a strength algorithm. All methods use inclined SLS strips.
    /// Each row limit is in cm²/m. Only the last row may be unbounded.
    pub fn design_rows_with_method(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<RowDesign, String> {
        self.make_plan(d, limits, background, method)?.finish(None)
    }
    fn make_plan<'a>(
        &'a self,
        d: &[Demand],
        limits: &'a RowLayout,
        background: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<Plan<'a>, String> {
        let mut model = *self;
        let s = &mut model.settings;
        [s.asbx, s.astx, s.asby, s.asty] =
            std::array::from_fn(|i| limits[i].first().map_or(0., |r| r.cover_mm));
        model.input(d)?;
        if d.iter().any(|v| {
            [v.design, v.design_long, v.normative, v.normative_long]
                .iter()
                .any(|f| f.n.iter().chain(&f.m).any(|x| !x.is_finite()))
        }) {
            return Err("Некорректные усилия".into());
        }
        let mut uls = Vec::new();
        let mut sls = Vec::new();
        for &v in d {
            if nonzero(v.design) || nonzero(v.design_long) {
                uls.push(Demand {
                    normative: Forces::default(),
                    normative_long: Forces::default(),
                    ..v
                });
            }
            if nonzero(v.normative) || nonzero(v.normative_long) {
                sls.push(Demand {
                    design: Forces::default(),
                    design_long: Forces::default(),
                    ..v
                });
            }
        }
        let empty = Demand {
            id: d[0].id,
            design: Forces::default(),
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        };
        if uls.is_empty() {
            uls.push(empty);
        }
        if sls.is_empty() {
            sls.push(empty);
        }
        let plan = Plan {
            shell: self,
            limits,
            background,
            method,
            uls,
            sls,
        };
        Ok(plan)
    }
}
impl Plan<'_> {
    fn finish(&self, previous: Option<RowLayout>) -> Result<RowDesign, String> {
        let plan = self;
        let strength = match previous {
            Some(rows) => rows,
            None => plan.strength()?,
        };
        let (rows, mut verification) = with_crack_cache(|| plan.service(&strength)).0?;
        Shell::require_strength_rows(&strength, &rows)?;
        if !plan.accepts(&rows)? {
            return Err("Итоговая проверка прочности не пройдена".into());
        }
        if rows != strength && matches!(plan.method, DesignMethod::Angular | DesignMethod::Combined)
        {
            if let Some(f) = self.shell.integer_strength_failure(&plan.uls, &rows)? {
                return Err(format!(
                    "Не подтверждена прочность · сочетание {} · {:.0}°",
                    f.combination,
                    f.angle_rad.to_degrees()
                ));
            }
        }
        verification.wall_effects = rows::effects(self.shell, &plan.uls, &rows)?;
        if !verification.passed() {
            return Err("Итоговая проверка трещин и площадей не пройдена".into());
        }
        Ok(RowDesign {
            strength,
            rows,
            verification,
        })
    }
}
impl Shell {
    pub(crate) fn single_rows(&self, a: [f64; 4]) -> RowLayout {
        let s = self.settings;
        std::array::from_fn(|i| {
            vec![BarRow {
                cover_mm: [s.asbx, s.astx, s.asby, s.asty][i],
                area_cm2: a[i],
                diameter_mm: None,
            }]
        })
    }

    /// One row per face and axis, using the covers in Settings.
    pub fn design_with_method(&self, d: &[Demand], method: DesignMethod) -> Result<Cell, String> {
        self.single_design(d, method, None)
    }
    pub(crate) fn stage_cell(
        &self,
        d: &[Demand],
        previous: Cell,
        stage: usize,
    ) -> Result<Cell, String> {
        let method = DesignMethod::default();
        if stage == 0 {
            let limits = self.single_rows([f64::INFINITY; 4]);
            let rows = self.make_plan(d, &limits, [None; 4], method)?.strength()?;
            let a = totals(&rows);
            Ok(Cell {
                verified: true,
                areas: a,
                strength_areas: Some(a),
                ..previous
            })
        } else {
            self.single_design(d, method, Some(self.single_rows(previous.areas)))
        }
    }
    fn single_design(
        &self,
        d: &[Demand],
        method: DesignMethod,
        previous: Option<RowLayout>,
    ) -> Result<Cell, String> {
        let r = self
            .make_plan(d, &self.single_rows([f64::INFINITY; 4]), [None; 4], method)?
            .finish(previous)?;
        let a = r.verification.areas;
        let c = r.verification.cracks?;
        let (governing_strength, governing_angle) = match method {
            DesignMethod::Combined | DesignMethod::Angular => {
                rows::governing(self, d, &r.strength)?
            }
            _ => (0, None),
        };
        Ok(Cell {
            areas: a,
            strength_areas: Some(totals(&r.strength)),
            crack_short: c.crack_short,
            crack_long: c.crack_long,
            crack_ratio: c.crack_ratio,
            verified: true,
            service_verified: true,
            diagnostic: String::new(),
            governing_strength,
            governing_angle,
            governing_crack: c.critical.map_or(0, |v| v.combination),
        })
    }
}

#[cfg(test)]
mod repair_tests {
    use super::*;

    #[test]
    fn repair_keeps_three_groups_at_their_seed() {
        let shell = Shell::plate(300., Settings::default());
        let limits = shell.single_rows([f64::INFINITY; 4]);
        let d = Demand {
            id: 1,
            design: Forces {
                n: [0.; 3],
                m: [130., 0., 0.],
            },
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        };
        let plan = shell
            .make_plan(&[d], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        let mut best = shell.single_rows([20., 6., 6., 6.]);
        let seed = [6.; 4];
        assert!(shell
            .integer_strength_failure(&[d], &shell.single_rows(seed))
            .unwrap()
            .is_some());
        plan.repair_direction(seed, &mut best);
        assert_eq!(totals(&best)[1..], [6.; 3]);
        assert!(totals(&best)[0] > 6. && totals(&best)[0] < 20.);
        assert!(plan.accepts(&best).unwrap());
        assert!(shell
            .integer_strength_failure(&[d], &best)
            .unwrap()
            .is_none());
    }

    #[test]
    fn moving_oblique_peak_can_be_covered_on_one_face() {
        let shell = Shell::plate(
            300.,
            Settings {
                concrete: 5,
                steel: 0,
                minimum_percent: 0.1,
                diameter_mm: 28.,
                ..Default::default()
            },
        );
        let d = Demand {
            id: 1,
            design: Forces::default(),
            design_long: Forces::default(),
            normative: Forces {
                n: [1115.9, -165.9, -151.9],
                m: [-41.66, -146.06, -11.94],
            },
            normative_long: Forces {
                n: [1031.55, -153.67, -139.32],
                m: [-38.42, -134.65, -11.12],
            },
        };
        let row = |cover_mm, area_cm2, d| BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: Some(d),
        };
        let limits = std::array::from_fn(|i| {
            if i < 2 {
                vec![row(48., 20.106, 16.), row(98., f64::INFINITY, 28.)]
            } else {
                vec![row(70., f64::INFINITY, 28.)]
            }
        });
        let plan = shell
            .make_plan(&[d], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        let base = plan.make([11.68, 22.30, 3., 18.67]).unwrap();
        let first = plan.make([34., 25., 6., 22.]).unwrap();
        let v = shell.check_rows(&[d], &base).unwrap();
        assert!(!v.passed());
        let k = shell
            .check_rows(&[d], &first)
            .unwrap()
            .cracks
            .unwrap()
            .critical
            .unwrap();
        let (p, v) = shell
            .face_topup(&[d], &limits, [None; 4], &base, &first, k)
            .unwrap();
        assert!(v.passed());
        assert_eq!(p[0], base[0]);
        assert_eq!(p[2], base[2]);
        assert!(Plan::above(&base, &p) && sum(&p) < sum(&first));
    }
}
