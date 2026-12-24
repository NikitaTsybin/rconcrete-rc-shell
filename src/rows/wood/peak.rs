//! Per-action peaks ranked by strain.
impl Shell {
    pub(crate) fn refined_strength_failure(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
    ) -> Result<Option<Direction>, String> {
        let (g, raw) = prepare(self, rows, demands)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        Ok(confirm(&g, &cases, rows))
    }

    /// Integer angles and principal directions, including both wall eccentricities.
    pub fn integer_strength_failure(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
    ) -> Result<Option<Direction>, String> {
        let (g, raw) = prepare(self, rows, demands)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        let angles: Vec<_> = (0..180).map(|a| (a as f64).to_radians()).collect();
        Ok(strength(&g, &cases, rows, &angles))
    }
}
use super::*;

// Verify the principal directions and the full degree grid first. A narrow
// failure may lie strictly between two valid integer angles. Refine both
// sides of every local strain peak, independently for each load state.
pub(in crate::rows) fn confirm(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
) -> Option<Direction> {
    if let Some(f) = strength(g, cases, rows, &[]) {
        return Some(f);
    }
    let mut grid = SearchGrid {
        g,
        rows,
        strips: (0..180).map(|_| None).collect(),
    };
    for (id, f, rb) in nonzero_strength(cases) {
        let state = State { id, f, rb };
        let at = |deg: f64| Direction {
            combination: id,
            angle_rad: deg.to_radians(),
        };
        let mut rank = [0.; 180];
        for (j, score) in rank.iter_mut().enumerate() {
            match grid.probe(state, j, true) {
                Err(_) => return Some(at(j as f64)),
                Ok(v) => *score = v.unwrap_or(f64::INFINITY),
            }
        }
        for j in 0..180 {
            let (left, center, right) = (rank[(j + 179) % 180], rank[j], rank[(j + 1) % 180]);
            if center.is_finite()
                && (center < left || center < right || (center == left && center == right))
            {
                continue;
            }
            for step in -9..=9 {
                if step == 0 {
                    continue;
                }
                let dir = at((j as f64 + step as f64 / 10.).rem_euclid(180.));
                let strip = StripRows::new(rows, g.h, dir.angle_rad, g.settings.diameter_mm);
                let mut sec = strip.section(g, false);
                sec.rb *= rb;
                if sec
                    .row_equilibrium(f.angle(dir.angle_rad), &strip.bars, false, None)
                    .is_none()
                {
                    return Some(dir);
                }
            }
        }
    }
    None
}

fn peaks(v: &[f64; 180]) -> Vec<usize> {
    (0..180)
        .step_by(15)
        .filter(|&j| {
            let a = v[(j + 165) % 180];
            let b = v[j];
            let c = v[(j + 15) % 180];
            b >= a && b >= c && (b > a || b > c)
        })
        .collect()
}
// Rank the existing strain diagram. This is not a load multiplier.
// In full compression the limiting extreme strain depends on the ratio
// of the two edge strains, reproducing Section::beta at utilization 1.
fn strain_score(state: ndm::State, h: f64, bars: &[(f64, f64)]) -> Option<f64> {
    let t = state.k.abs() * h * 0.5;
    let low = state.e - t;
    let high = state.e + t;
    if !low.is_finite() || !high.is_finite() {
        return None;
    }
    let concrete = if low >= 0. {
        0.
    } else if high < 0. {
        -low / (0.0035 - 0.0015 * high / low)
    } else {
        -low / 0.0035
    };
    let mut u = concrete;
    for &(_, z) in bars {
        u = u.max((state.e + state.k * z).abs() / 0.025);
    }
    (u.is_finite() && u <= 1. + 1e-7).then_some(u)
}

struct SearchGrid<'a> {
    g: &'a Group,
    rows: &'a RowLayout,
    strips: Vec<Option<(StripRows, ndm::Section)>>,
}
pub(crate) fn governing(
    shell: &Shell,
    d: &[Demand],
    rows: &RowLayout,
) -> Result<(u64, Option<f64>), String> {
    let (g, raw) = prepare(shell, rows, d)?;
    let (cases, _) = actions(&g, &raw, rows)?;
    let mut grid = SearchGrid {
        g: &g,
        rows,
        strips: (0..180).map(|_| None).collect(),
    };
    let mut result = (0, None);
    let mut worst = -1.;
    for action in states(&cases) {
        let j = grid
            .action(action, None)
            .map_err(|j| format!("Нет равновесия при {}°, сочетание {}", j, action.id))?;
        let rank = grid.probe(action, j, true).ok().flatten().unwrap_or(1.);
        if rank > worst {
            worst = rank;
            result = (action.id, Some((j as f64).to_radians()));
        }
    }
    Ok(result)
}
impl SearchGrid<'_> {
    fn probe(&mut self, s: State, j: usize, rank: bool) -> Result<Option<f64>, usize> {
        let a = (j as f64).to_radians();
        let (strip, sec) = self.strips[j].get_or_insert_with(|| {
            let strip = StripRows::new(self.rows, self.g.h, a, self.g.settings.diameter_mm);
            let section = strip.section(self.g, false);
            (strip, section)
        });
        let nm = s.f.angle(a);
        let mut section = *sec;
        section.rb *= s.rb;
        let state = section
            .row_equilibrium(nm, &strip.bars, false, None)
            .ok_or(j)?;
        Ok(if !rank {
            None
        } else {
            strain_score(state, section.h, &strip.bars)
        })
    }

    fn action(&mut self, s: State, last: Option<usize>) -> Result<usize, usize> {
        let mut u = [-1.; 180];
        let mut fallback = false;
        let mut best = 0;
        let mut visit = |j: usize, values: &mut [f64; 180], all: &mut bool| -> Result<(), usize> {
            if values[j] < 0. {
                if let Some(value) = self.probe(s, j, true)? {
                    values[j] = value;
                    if values[j] > values[best] {
                        best = j;
                    }
                } else {
                    *all = true;
                    values[j] = 0.;
                }
            }
            Ok(())
        };
        // A previous maximum is an extra probe. It never replaces a coarse point.
        if let Some(j) = last {
            visit(j, &mut u, &mut fallback)?;
        }
        for j in (0..180).step_by(15) {
            visit(j, &mut u, &mut fallback)?;
        }
        let candidates = peaks(&u);
        if candidates.is_empty() {
            fallback = true;
        }
        for j in candidates {
            let mut center = j;
            for step in [3, 1] {
                let radius = if step == 3 { 12 } else { 2 };
                let start = center;
                for d in (step..=radius).step_by(step) {
                    for k in [(start + d) % 180, (start + 180 - d) % 180] {
                        visit(k, &mut u, &mut fallback)?;
                        if u[k] > u[center] {
                            center = k;
                        }
                    }
                }
            }
        }
        // Degenerate capacity interval or unresolved plateau: no pruning.
        if fallback {
            for j in 0..180 {
                if u[j] < 0. {
                    self.probe(s, j, false)?;
                }
            }
        }
        Ok(best)
    }
}

pub(super) fn check(
    g: &Group,
    rows: &RowLayout,
    data: &[State],
    last: &mut [Option<usize>],
) -> Option<(usize, usize)> {
    let mut grid = SearchGrid {
        g,
        rows,
        strips: (0..180).map(|_| None).collect(),
    };
    for (i, &s) in data.iter().enumerate() {
        match grid.action(s, last[i]) {
            Ok(j) => last[i] = Some(j),
            Err(j) => {
                last[i] = Some(j);
                return Some((i, j));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn public_verification_checks_between_valid_integer_angles() {
        let s = Shell::plate(
            1100.,
            Settings {
                concrete: 5,
                steel: 0,
                asbx: 56.,
                astx: 72.,
                asby: 88.,
                asty: 44.,
                ..Default::default()
            },
        );
        let b = 4. * std::f64::consts::PI;
        let bars = s.single_rows([13.35, b, 28.38, b]);
        let d = [Demand {
            id: 17,
            design: Forces {
                n: [669.342108, 849.954123, -83.087136],
                m: [160.456407, 681.552368, -53.264819],
            },
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        }];
        assert!(s.integer_strength_failure(&d, &bars).unwrap().is_none());
        let hit = s.check_rows(&d, &bars).unwrap().strength_failure.unwrap();
        assert_eq!(hit.combination, 17);
        assert!((134.0..135.0).contains(&hit.angle_rad.to_degrees()));
    }

    #[test]
    fn compression_limit_matches_ndm_for_both_sides() {
        let sec = ndm::Section {
            h: 500.,
            ab: 56.,
            at: 72.,
            rb: 17.,
            rt: 1.,
            eb: 30000.,
            rs: 435.,
            rsc: 400.,
        };
        for i in -50..=50 {
            let k = i as f64 * 0.0001 / (0.5 * sec.h);
            for f in [0.25, 0.5, 1.] {
                let state = ndm::State {
                    e: f * sec.beta(k),
                    k: f * k,
                    residual: 0.,
                };
                let u = strain_score(state, sec.h, &[(12., -194.), (16., 178.)]).unwrap();
                assert!((u - f).abs() < 1e-12);
            }
        }
    }
    #[test]
    fn tension_and_zero_use_actual_row_strains() {
        let rows = [(1., 15.), (3., -45.), (2., 40.)];
        let rank = |e, k| strain_score(ndm::State { e, k, residual: 0. }, 100., &rows);
        assert_eq!(rank(0., 0.), Some(0.));
        assert_eq!(rank(0.025, 0.), Some(1.));
        assert!((rank(0.01, 0.0001).unwrap() - 0.014 / 0.025).abs() < 1e-12);
        assert!((rank(0.01, -0.0001).unwrap() - 0.0145 / 0.025).abs() < 1e-12);
        assert_eq!(rank(f64::NAN, 0.), None);
    }
    #[test]
    fn peaks_wrap_around_and_include_flat_edges() {
        let mut v = [0.; 180];
        assert!(peaks(&v).is_empty());
        v[0] = 1.;
        v[165] = 1.;
        v[90] = 0.7;
        assert_eq!(peaks(&v), vec![0, 90, 165]);
    }
}
