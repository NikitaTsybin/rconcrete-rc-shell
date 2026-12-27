//! Row-aware sizing and fixed-layout checks on a metre strip.
use super::*;
mod angular;
mod cross;
pub use cross::LayeredFailure;
mod face;
pub(crate) use angular::with_crack_cache;
mod study;
mod wood;
pub use study::*;
pub(crate) use wood::Tracker;
pub use wood::{DesignMethod, WoodLimit, WoodRule};

/// Distance from the corresponding face to the axis (mm), steel area (cm²/m).
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct BarRow {
    pub cover_mm: f64,
    pub area_cm2: f64,
    /// Diameter for crack spacing. None uses Settings::diameter_mm.
    #[serde(default)]
    pub diameter_mm: Option<f64>,
}

/// X−, X+, Y−, Y+. Each list runs from the surface towards mid-depth.
/// In design input, each area is an upper limit for that row.
pub type RowLayout = [Vec<BarRow>; 4];

/// Optional background mesh on one face and axis. Up to and including
/// its area use this diameter. Beyond it use the diameters from the row limits.
#[derive(Clone, Copy, Debug)]
pub struct Background {
    pub area_cm2: f64,
    pub diameter_mm: f64,
}

#[derive(Debug)]
pub struct RowDesign {
    pub strength: RowLayout,
    pub rows: RowLayout,
    pub verification: Verification,
}

pub(crate) fn totals(rows: &RowLayout) -> [f64; 4] {
    std::array::from_fn(|i| rows[i].iter().map(|r| r.area_cm2).sum())
}

pub(super) mod review;
pub(crate) fn fits(rows: &RowLayout, h: f64) -> bool {
    totals(rows).iter().sum::<f64>() < 10. * h
}

fn prepare(
    shell: &Shell,
    rows: &RowLayout,
    demands: &[Demand],
) -> Result<(Group, Vec<Combined>), String> {
    let model = prepare_limits(shell, rows, demands)?;
    if !fits(rows, shell.thickness_mm) {
        return Err("Сумма площадей арматуры исчерпывает сечение. Проверьте единицы см²/м".into());
    }
    Ok(model)
}

// Вместимости рядов задают независимые границы поиска. Проверяем заполнение
// сечения только для фактической раскладки, включая пробные варианты.
fn prepare_limits(
    shell: &Shell,
    rows: &RowLayout,
    demands: &[Demand],
) -> Result<(Group, Vec<Combined>), String> {
    let mut model = *shell;
    for (i, layer) in rows.iter().enumerate() {
        let mut last = 0.;
        for r in layer {
            if r.diameter_mm.is_some_and(|d| !(6.0..=40.0).contains(&d)) {
                return Err(format!("Проверьте диаметр ряда в группе {}", i + 1));
            }
            if !r.area_cm2.is_finite()
                || r.area_cm2 <= 0.
                || !r.cover_mm.is_finite()
                || r.cover_mm <= 0.
                || r.cover_mm < last
                || r.cover_mm >= shell.thickness_mm / 2.
            {
                return Err(format!("Группа {}: нужны положительные площади и положительные неубывающие привязки до середины сечения",i+1));
            }
            last = r.cover_mm;
        }
        if layer.is_empty() || !layer.iter().map(|r| r.area_cm2).sum::<f64>().is_finite() {
            return Err(format!("Проверьте площади рядов группы {}", i + 1));
        }
    }
    let s = &mut model.settings;
    [s.asbx, s.astx, s.asby, s.asty] = std::array::from_fn(|i| rows[i][0].cover_mm);
    let input = model.input(demands)?;
    let c = combinations(&input)?;
    for item in &c {
        if let Some(err) = item.wall_errors.get(&0) {
            return Err(err.clone());
        }
    }
    let mut group = input.groups.into_iter().next().unwrap();
    if shell.second_order || !group.settings.wall_height {
        group.wall = None;
    }
    Ok((group, c))
}

fn actions(
    g: &Group,
    raw: &[Combined],
    rows: &RowLayout,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    if g.wall.is_none() {
        return Ok((raw.to_vec(), vec![]));
    }
    let iy = rows[2..]
        .iter()
        .flatten()
        .map(|r| r.area_cm2 * 1e-4 * ((0.5 * g.h - r.cover_mm) / 1000.).powi(2))
        .sum();
    wall::fixed_rows(g, raw, iy)
}

pub(crate) fn effects(
    shell: &Shell,
    d: &[Demand],
    rows: &RowLayout,
) -> Result<Vec<WallEffect>, String> {
    let (g, c) = prepare(shell, rows, d)?;
    Ok(actions(&g, &c, rows)?.1)
}
pub(crate) use wood::governing;
// Strength checks only need geometry. Keep bond data out of their hot path.
type StripRows = Projection<()>;
type ServiceRows = Projection<Vec<f64>>;
struct Projection<P> {
    // Effective layers in the inclined strip, exterior rows first on each face.
    bars: Vec<(f64, f64)>,
    split: usize,
    perimeters: P,
    cover: [f64; 2],
}

// Ширины, отношение нагрузок, растяжение, зазор, осевая ветвь, использование стали.
type RowWidths = (Vec<f64>, f64, bool, f64, bool, f64);
impl<P> Projection<P> {
    fn section(&self, g: &Group, service: bool) -> ndm::Section {
        g.settings
            .section(g.h, self.cover[0], self.cover[1], service)
    }

    fn project(
        rows: &RowLayout,
        h: f64,
        theta: f64,
        mut perimeters: P,
        mut add: impl FnMut(&mut P, usize, f64, &BarRow),
    ) -> Self {
        let mut bars = Vec::with_capacity(rows.iter().map(Vec::len).sum());
        let mut split = 0;
        let mut cover = [f64::INFINITY; 2];
        let c = theta.cos().powi(2);
        let s = theta.sin().powi(2);
        for (face, outer) in cover.iter_mut().enumerate() {
            // Each physical layer keeps its own elevation. Projection changes
            // the area only. The equivalent diameter is used for bond spacing,
            // never for the strain, force or moment of a layer.
            for (index, weight) in [(face, c), (face + 2, s)] {
                for row in &rows[index] {
                    let a = row.area_cm2 * weight;
                    if a < 1e-14 {
                        continue;
                    }
                    let d = row.cover_mm;
                    *outer = outer.min(d);
                    let z = if face == 0 { d - h / 2. } else { h / 2. - d };
                    // Keep equal elevations distinct and in input order.
                    let pos = split
                        + bars[split..].partition_point(|&(_, t): &(f64, f64)| t.abs() >= z.abs());
                    bars.insert(pos, (a, z));
                    add(&mut perimeters, pos, a, row);
                }
            }
            if face == 0 {
                split = bars.len()
            }
        }
        Self {
            bars,
            split,
            cover,
            perimeters,
        }
    }
}

impl StripRows {
    fn new(rows: &RowLayout, h: f64, theta: f64) -> Self {
        Self::project(rows, h, theta, (), |_, _, _, _| {})
    }
}
impl ServiceRows {
    fn new(rows: &RowLayout, h: f64, theta: f64, default_diameter: f64) -> Self {
        let bond = Vec::with_capacity(rows.iter().map(Vec::len).sum());
        Self::project(rows, h, theta, bond, |values, pos, a, row| {
            values.insert(pos, a / row.diameter_mm.unwrap_or(default_diameter));
        })
    }

    fn tension(&self, e: f64, k: f64) -> ([f64; 2], [f64; 2]) {
        let mut area = [0.; 2];
        let mut perimeter = [0.; 2];
        for (i, &(a, z)) in self.bars.iter().enumerate() {
            if e + k * z > 0. {
                let f = usize::from(i >= self.split);
                area[f] += a;
                perimeter[f] += self.perimeters[i];
            }
        }
        let diameter = std::array::from_fn(|f| {
            if perimeter[f] > 0. {
                equivalent_diameter(area[f], perimeter[f])
            } else {
                0.
            }
        });
        (area, diameter)
    }

    fn widths(
        &self,
        g: &Group,
        load: [f64; 2],
        grid: &mut Vec<Option<[f64; 3]>>,
        law: CrackLaw,
        #[allow(unused_variables, unused_mut)] mut probe: Option<&mut Vec<[f64; 7]>>,
    ) -> Result<RowWidths, String> {
        self.traced(g, load, grid, law, probe, None)
    }
    fn traced(
        &self,
        g: &Group,
        load: [f64; 2],
        grid: &mut Vec<Option<[f64; 3]>>,
        law: CrackLaw,
        #[allow(unused_variables, unused_mut)] mut probe: Option<&mut Vec<[f64; 7]>>,
        trace: Option<&mut Option<angular::Trace>>,
    ) -> Result<RowWidths, String> {
        let steel_ratio = |s: ndm::State| {
            self.bars
                .iter()
                .map(|&(_, z)| (s.e + s.k * z).abs())
                .fold(0., f64::max)
                * 200_000.
                / STEEL[g.settings.steel].3
        };
        let mut out = vec![0.; self.bars.len()];
        if load.iter().all(|v| v.abs() < 1e-10) {
            return Ok((out, 0., false, -1., false, 0.));
        }
        let sec = self.section(g, true);
        let boundary = {
            use crate::strain::Trial;
            let candidate = sec.strain_trial(load, &self.bars);
            match candidate {
                Trial::Clear(t) => {
                    return Ok((
                        out,
                        0.,
                        false,
                        t.e - sec.beta_crack(t.k),
                        false,
                        steel_ratio(t),
                    ))
                }
                Trial::Crack(b) => Some(b),
                Trial::Retry => sec.row_crack_ray(load, &self.bars, true, Some(grid)),
            }
        };
        let Some((lambda, pre)) = boundary.filter(|b| b.0 <= 1. + 1e-8) else {
            let seed = boundary.map(|(k, t)| ndm::State {
                e: t.e / k,
                k: t.k / k,
                residual: 0.,
            });
            let t = sec
                .row_equilibrium(load, &self.bars, true, seed)
                .ok_or("Нет равновесия до образования трещин")?;
            let ratio = 0.;
            return Ok((out, ratio, false, -1., false, steel_ratio(t)));
        };
        // Критерий образования при фактической нагрузке одинаков для обоих вариантов.
        let mut path = g.settings.crack_path;
        let (fraction, pre, at_crc) = if path == CrackPath::FixedN && load[1].abs() > 1e-10 {
            let axial = [load[0], 0.];
            let first = if load[0] > 0. {
                match sec.strain_trial(axial, &self.bars) {
                    crate::strain::Trial::Clear(_) => None,
                    crate::strain::Trial::Crack(b) => Some(b),
                    crate::strain::Trial::Retry => sec.row_crack_ray(axial, &self.bars, true, None),
                }
                .filter(|b| b.0 <= 1. + 1e-8)
            } else {
                None
            };
            if let Some((k, t)) = first {
                (0., t, [k * load[0], 0.])
            } else if (lambda - 1.).abs() <= 1e-8 {
                // На самой границе фиксируем фактическую пару N,M. Допуск
                // по лучу нельзя переносить на долю почти нулевого момента.
                (1., pre, load)
            } else {
                let (k, t) = sec.fixed_n(load, &self.bars).ok_or_else(|| {
                    format!(
                        "Граница трещины при N={} и M={}, λ={lambda}",
                        load[0], load[1]
                    )
                })?;
                (k, t, [load[0], load[1] * k])
            }
        } else {
            path = CrackPath::Proportional;
            (lambda, pre, load.map(|v| v * lambda))
        };
        let crc = sec
            .row_equilibrium(at_crc, &self.bars, false, Some(pre))
            .ok_or_else(|| {
                format!(
                    "Нет равновесия при образовании трещины, N={}, M={}",
                    at_crc[0], at_crc[1]
                )
            })?;
        let state = sec
            .row_equilibrium(load, &self.bars, false, Some(crc))
            .ok_or("Нет равновесия при нормативных усилиях")?;
        if let Some(t) = trace {
            *t = Some(angular::Trace {
                path,
                lambda: fraction,
                pre,
                crc,
                state,
            })
        }
        let steel = steel_ratio(crc).max(steel_ratio(state));
        let phi3 = match law {
            CrackLaw::FullTension => {
                let Some(phi) = service_phi3(state, sec) else {
                    return Ok((out, 1. / lambda, false, 0., fraction == 0., steel));
                };
                phi
            }
            // Explicit diagnostics only, never used in sizing.
            #[cfg(test)]
            CrackLaw::Sign => {
                if load[0] > 0. {
                    1.2
                } else {
                    1.
                }
            }
        };
        let (at, diameter) = self.tension(state.e, state.k);
        #[cfg(test)]
        let reduced = probe
            .as_ref()
            .and_then(|_| study::elastic(&sec, &self.bars, load, state));
        for (i, &(_, z)) in self.bars.iter().enumerate() {
            let f = usize::from(i >= self.split);
            let sigma = sec.steel(state.e + state.k * z);
            let sigma_crc = sec.steel(crc.e + crc.k * z);
            let width = row_width(
                diameter[f],
                g.h,
                at[f],
                g.h / 2. - z.abs(),
                phi3,
                pre,
                [sigma_crc, sigma],
            );
            out[i] = width;
            #[cfg(test)]
            if let Some(diag) = probe.as_mut() {
                let nominal = phi3;
                let smooth = study::factor(load, g.h);
                let ps = (1. - 0.8 * sigma_crc.max(0.) / sigma.max(1e-14)).clamp(0.2, 1.);
                let plain = width / nominal;
                let axial_steel = if sigma > 0. {
                    reduced
                        .map(|(e, k)| (200000. * (e + k * z)).max(0.))
                        .unwrap_or(f64::NAN)
                } else {
                    0.
                };
                let with_stress = if sigma > 0. {
                    width * axial_steel / sigma
                } else {
                    0.
                };
                diag[i] = [
                    width,
                    plain * smooth,
                    plain,
                    width / ps,
                    width / ps * (1. - 0.8 * lambda).clamp(0.2, 1.),
                    0.5 * nominal * ps * sigma.max(0.) / 200000. * (10. * diameter[f]).max(100.),
                    with_stress,
                ];
            }
        }
        Ok((
            out,
            1. / lambda,
            full_tension(state, g.h),
            0.,
            fraction == 0.,
            steel,
        ))
    }
}
// Only for ULS feasibility. Keep the first witness, distinguish short and sustained
// strengths and never combine separate full/long SLS pairs.
fn nonzero_strength(cases: &[Combined]) -> Vec<(u64, Forces, Duration)> {
    let mut list: Vec<(u64, Forces, Duration)> = Vec::new();
    for c in cases {
        for (f, duration) in c.strength(0) {
            if f.n == [0.; 3] && f.m == [0.; 3] {
                continue;
            }
            if list
                .iter()
                .any(|(_, v, r)| *r == duration && v.n == f.n && v.m == f.m)
            {
                continue;
            }
            list.push((c.id, f, duration));
        }
    }
    list
}
fn strength(g: &Group, cases: &[Combined], rows: &RowLayout, angles: &[f64]) -> Option<Direction> {
    let states = nonzero_strength(cases);
    if states.is_empty() {
        return None;
    }
    for &(id, f, duration) in &states {
        for angle in f.principal_angles() {
            let strip = StripRows::new(rows, g.h, angle);
            let mut q = strip.section(g, false);
            duration.apply(&mut q, g.settings.concrete_factors);
            if q.row_equilibrium(f.angle(angle), &strip.bars, false, None)
                .is_none()
            {
                return Some(Direction {
                    combination: id,
                    angle_rad: angle,
                });
            }
        }
    }
    for &angle in angles {
        let strip = StripRows::new(rows, g.h, angle);
        let sec = strip.section(g, false);
        for &(id, f, duration) in &states {
            let mut q = sec;
            duration.apply(&mut q, g.settings.concrete_factors);
            if q.row_equilibrium(f.angle(angle), &strip.bars, false, None)
                .is_none()
            {
                return Some(Direction {
                    combination: id,
                    angle_rad: angle,
                });
            }
        }
    }
    None
}

fn service(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
    angles: &[f64],
    early: bool,
    law: CrackLaw,
) -> Result<CrackReport, String> {
    service_scan(g, cases, rows, angles, early, law, |_, _, _, _| {})
}
fn service_scan(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
    angles: &[f64],
    early: bool,
    law: CrackLaw,
    mut record: impl FnMut(usize, f64, u8, [f64; 2]),
) -> Result<CrackReport, String> {
    let mut report = CrackReport::default();
    for &angle in angles {
        let strip = ServiceRows::new(rows, g.h, angle, g.settings.diameter_mm);
        let mut grid = vec![];
        for (case_index, c) in cases.iter().enumerate() {
            let mut peak = 0.0_f64;
            let project = |force: &Forces| force.angle(angle);
            let f = project(&c.norm[0]);
            let l = project(&c.long[0]);
            let mut calc = |a| {
                strip
                    .widths(g, a, &mut grid, law, None)
                    .map_err(|e| format!("РСУ {}, угол {:.2}°: {e}", c.id, angle.to_degrees()))
            };
            let full = calc(f)?;
            let long = if f == l {
                full.clone()
            } else if !early {
                angular::long_width(rows, law, angle, l, || calc(l))?
            } else {
                calc(l)?
            };
            let steel = full.5.max(long.5);
            let previous = report.criterion();
            report.steel_utilization = report.steel_utilization.max(steel);
            if report.criterion() > previous {
                report.critical = Some(Direction {
                    combination: c.id,
                    angle_rad: angle,
                });
                report.governing_crack = c.id;
            }
            if steel > 1. + 1e-7 {
                peak = steel;
            }
            report.crack_ratio = report.crack_ratio.max(full.1).max(long.1);
            for (a, b) in full.0.iter().zip(&long.0) {
                // Combine widths for the same row before enveloping.
                let sh = a + 0.4 * b;
                let lg = 1.4 * b;
                if !sh.is_finite() || !lg.is_finite() {
                    return Err("Некорректная ширина трещины".into());
                }
                report.crack_short = report.crack_short.max(sh);
                report.crack_long = report.crack_long.max(lg);
                let ratio = (sh / g.settings.acrcsh).max(lg / g.settings.acrcl);
                peak = peak.max(ratio);
                let previous = report.criterion();
                report.utilization = report.utilization.max(ratio);
                if report.criterion() > previous {
                    report.critical = Some(Direction {
                        combination: c.id,
                        angle_rad: angle,
                    });
                    report.governing_crack = c.id;
                }
                if early && report.criterion() > 1. + 1e-8 {
                    return Ok(report);
                }
            }
            let mut flags = u8::from(full.2) + 2 * u8::from(long.2);
            flags |= 4 * u8::from(full.1 >= 1. / (1. + 1e-8));
            flags |= 8 * u8::from(long.1 >= 1. / (1. + 1e-8));
            flags |= 16 * u8::from(full.4) + 32 * u8::from(long.4);
            record(case_index, peak, flags, [full.3, long.3]);
        }
    }
    Ok(report)
}

impl Shell {
    /// Fixed, individually positioned rows. Row covers replace the four default covers.
    pub fn check_rows(&self, demands: &[Demand], rows: &RowLayout) -> Result<Verification, String> {
        self.verify_rows(demands, rows, CrackLaw::FullTension, true, false)
    }
    // В оптимизатор возвращается только полный отчёт для прошедшего кандидата.
    // Уже обнаруженное превышение исключает вариант без продолжения обхода.
    pub(crate) fn feasible_trial(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
    ) -> Option<Verification> {
        self.verify_rows(demands, rows, CrackLaw::FullTension, true, true)
            .ok()
            .filter(Verification::passed)
    }
    /// Intermediate trials use adaptive scans. Never use these as final acceptance.
    pub(crate) fn check_rows_with_law(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
        law: CrackLaw,
    ) -> Result<Verification, String> {
        self.verify_rows(demands, rows, law, false, false)
    }
    fn verify_rows(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
        law: CrackLaw,
        confirm: bool,
        reject_only: bool,
    ) -> Result<Verification, String> {
        let (g, raw) = prepare(self, rows, demands)?;
        let (cases, wall_effects) = actions(&g, &raw, rows)?;
        let angles = if confirm {
            Vec::new()
        } else {
            adaptive_angles(&g, &cases)
        };
        let areas = totals(rows);
        let min = g.settings.minimum_percent * g.h / 10.;
        let max = g.settings.area_limit(g.h);
        Ok(Verification {
            warnings: self.load_warnings(demands, areas),
            areas,
            within_area_limits: areas.iter().all(|a| *a >= min - 1e-10 && *a <= max + 1e-10),
            strength_failure: if confirm {
                wood::confirm_strength(&g, &cases, rows)
            } else {
                strength(&g, &cases, rows, &angles)
            },
            cracks: if confirm {
                angular::confirm_widths(&g, &cases, rows, law, reject_only)
            } else {
                angular::envelope(&g, &cases, rows, &angles, false, law)
            }
            .map(|mut report| {
                report.shear_failure = self.concrete_shear_failure(demands);
                report
            }),
            wall_effects,
        })
    }
}

// Hundredths of cm²/m. An inner row only opens when the previous one is full.
type Units = [u32; 4];
// One rounding step for each of the four face/direction groups.
pub(crate) const ROUNDING_WINDOW: f64 = 4. * 0.01;
pub(crate) fn units(area: f64) -> u32 {
    (area * 100. + 1e-8).floor() as u32
}
#[cfg(test)]
fn allocate(limits: &RowLayout, amounts: Units) -> RowLayout {
    allocate_capped(limits, amounts, f64::INFINITY)
}
pub(crate) fn allocate_capped(limits: &RowLayout, amounts: Units, max: f64) -> RowLayout {
    std::array::from_fn(|i| {
        let mut rem = amounts[i] as f64 / 100.;
        let mut rows = Vec::new();
        for r in &limits[i] {
            if rem <= 1e-10 {
                break;
            }
            let gap = r.area_cm2 - rem;
            let area = if gap > 0.
                && gap < 0.01 - 1e-10
                && amounts[i] as f64 / 100. + gap <= max + 1e-10
            {
                r.area_cm2
            } else {
                rem.min(r.area_cm2)
            };
            rows.push(BarRow {
                area_cm2: area,
                ..*r
            });
            rem -= area;
        }
        debug_assert!(rem < 1e-8);
        rows
    })
}

pub(crate) fn apply_background(rows: &mut RowLayout, background: [Option<Background>; 4]) {
    for (group, bg) in rows.iter_mut().zip(background) {
        if let Some(bg) = bg {
            if group.len() == 1 && group[0].area_cm2 <= bg.area_cm2 + 1e-10 {
                // Preserve the exact area of the background mesh at a rounded lower bound.
                group[0].area_cm2 = bg.area_cm2;
                group[0].diameter_mm = Some(bg.diameter_mm);
            }
        }
    }
}
struct Search<'a> {
    law: CrackLaw,
    group: &'a Group,
    raw: &'a [Combined],
    limits: &'a RowLayout,
    background: [Option<Background>; 4],
    last_error: Option<String>,
    active_fit: Vec<usize>,
    critical: Vec<(usize, f64)>,
    unbounded: [bool; 4],
}
impl Search<'_> {
    fn layout(&self, areas: Units) -> RowLayout {
        let mut rows = allocate_capped(
            self.limits,
            areas,
            self.group.settings.maximum_area(self.group.h),
        );
        apply_background(&mut rows, self.background);
        rows
    }

    fn trial(&mut self, areas: Units, cracks: bool) -> bool {
        let rows = self.layout(areas);
        if !fits(&rows, self.group.h) {
            return false;
        }
        let check = || -> Result<bool, String> {
            if cracks && !self.active_fit.is_empty() {
                for &ci in &self.active_fit {
                    {
                        if let Some(&(_, a)) = self.critical.iter().rev().find(|&&(j, _)| j == ci) {
                            let c = &self.raw[ci];
                            if service(
                                self.group,
                                std::slice::from_ref(c),
                                &rows,
                                &[a],
                                true,
                                self.law,
                            )?
                            .criterion()
                                > 1. + 1e-8
                            {
                                return Ok(false);
                            }
                            if let Some(u) = angular::around(self.group, c, &rows, self.law, a) {
                                if u > 1. + 1e-8 {
                                    return Ok(false);
                                }
                                if u < 0.99999 {
                                    continue;
                                }
                            }
                        }
                    }
                    let r = angular::scan_case(self.group, &self.raw[ci], &rows, self.law)
                        .map_err(|(_, msg)| msg)?;
                    if r.criterion() > 1. + 1e-8 {
                        return Ok(false);
                    }
                }
                return Ok(true);
            }
            if cracks && !self.critical.is_empty() {
                for &(ci, angle) in &self.critical {
                    let c = std::slice::from_ref(&self.raw[ci]);
                    if service(self.group, c, &rows, &[angle], true, self.law)?.criterion()
                        > 1. + 1e-8
                    {
                        return Ok(false);
                    }
                }
                // The complete strength and service envelopes are always
                // verified after refinement, including changes in wall eta.
                return Ok(true);
            }
            let (cases, _) = actions(self.group, self.raw, &rows)?;
            let angles = adaptive_angles(self.group, &cases);
            if strength(self.group, &cases, &rows, &angles).is_some() {
                return Ok(false);
            }
            if !cracks {
                return Ok(true);
            }
            Ok(
                angular::envelope(self.group, &cases, &rows, &angles, true, self.law)?.criterion()
                    <= 1. + 1e-8,
            )
        };
        match check() {
            Ok(ok) => ok,
            Err(e) => {
                self.last_error = Some(e);
                false
            }
        }
    }

    // Correct the governing cracks with the smallest tested increase in
    // total area. A nearly vertical strip must not be corrected by blindly
    // filling the less effective horizontal direction first.
    fn supplement(&mut self, current: Units, angle: f64) -> Option<Units> {
        let max = units(self.group.settings.maximum_area(self.group.h));
        let cap: Units = std::array::from_fn(|i| {
            units(self.limits[i].iter().map(|v| v.area_cm2).sum()).min(max)
        });
        let order = if angle.sin().abs() > angle.cos().abs() {
            [4u32, 8, 1, 2]
        } else {
            [1, 2, 4, 8]
        };
        let mut best = None;
        let mut budget = u32::MAX;
        for mask in order.into_iter().chain([5, 10, 3, 12, 15]) {
            let mut ids: Vec<usize> = (0..4)
                .filter(|&i| (1 << i) & mask != 0 && current[i] < cap[i])
                .collect();
            if ids.is_empty() || ids.len() != mask.count_ones() as usize {
                continue;
            }
            ids.sort_by_key(|&i| cap[i] - current[i]);
            let room = ids
                .iter()
                .map(|&i| cap[i] - current[i])
                .sum::<u32>()
                .min(budget.saturating_sub(1));
            let make = |mut change: u32| {
                let mut q = current;
                for (k, &i) in ids.iter().enumerate() {
                    let add = (change / (ids.len() - k) as u32).min(cap[i] - current[i]);
                    q[i] += add;
                    change -= add;
                }
                q
            };
            let mut lo = 0;
            // Crack width can jump upwards as soon as a group needs
            // supplementary bars. Test the last area below each jump.
            let mut steps = Vec::new();
            for &i in &ids {
                if let Some(bg) = self.background[i] {
                    let stop = units(bg.area_cm2);
                    if current[i] < stop && make(room)[i] > stop {
                        let (mut left, mut right) = (0, room);
                        while right - left > 1 {
                            let mid = (right + left) / 2;
                            if make(mid)[i] <= stop {
                                left = mid
                            } else {
                                right = mid
                            }
                        }
                        if left > 0 {
                            steps.push(left);
                        }
                    }
                }
            }
            steps.sort_unstable_by(|a, b| b.cmp(a));
            let mut next_step = |from, target: u32| {
                while steps.last().is_some_and(|&x| x <= from) {
                    steps.pop();
                }
                target.min(steps.last().copied().unwrap_or(room))
            };
            let mut hi = next_step(0, room.min(100));
            while hi > 0 && !self.trial(make(hi), true) {
                lo = hi;
                if hi == room {
                    break;
                }
                hi = next_step(hi, (hi * 2).min(room));
            }
            if hi <= lo {
                continue;
            }
            while hi - lo > 1 {
                let mid = (lo + hi) / 2;
                if self.trial(make(mid), true) {
                    hi = mid
                } else {
                    lo = mid
                }
            }
            best = Some(make(hi));
            budget = hi;
            if hi == 1 {
                break;
            }
        }
        best
    }
    fn fit(&mut self, lower: Units, cracks: bool, hint: Option<Units>) -> Result<Units, String> {
        if self.trial(lower, cracks) {
            return Ok(lower);
        }
        let max = units(self.group.settings.maximum_area(self.group.h));
        let mut cap = [0u32; 4];
        let count = self.limits.iter().map(Vec::len).max().unwrap();
        for depth in 0..count {
            for (i, val) in cap.iter_mut().enumerate() {
                if let Some(row) = self.limits[i].get(depth) {
                    *val = val.saturating_add(units(row.area_cm2)).min(max);
                }
            }
            if (0..4).any(|i| cap[i] < lower[i]) {
                continue;
            }
            let mut cap = cap;
            if depth + 1 < count {
                // No finite capacity to test for a group without a user cap.
                // Do not fill it to the numerical guard just to avoid X inner steel.
                for i in 0..4 {
                    if self.unbounded[i] && self.limits[i].len() <= depth + 1 {
                        cap[i] = cap[i].min(hint.unwrap_or(lower)[i].max(lower[i]));
                    }
                }
            }
            let target = hint
                .map(|v| std::array::from_fn(|i| v[i].clamp(lower[i], cap[i])))
                .unwrap_or(lower);
            // Reuse a satisfactory one-row proposal exactly. It must pass our
            // fixed-layout check, even when no further row is requested.
            let feasible = target != lower && self.trial(target, cracks);
            if depth == 0 && feasible && hint == Some(target) {
                return Ok(target);
            }
            // Try expanding only groups which are actually short of row
            // capacity, then the associated face. Growing a compressed
            // opposite face can otherwise mask a cheaper tension-side layout.
            let mut best = target;
            if !feasible {
                let mut candidates = Vec::new();
                // Increase only the groups needing an inner row before
                // increasing unconstrained areas on the opposite face.
                if let Some(v) = hint {
                    for step in [1.25, 1.6, 2., 3.] {
                        let mut q = target;
                        for i in 0..4 {
                            if v[i] > units(self.limits[i][0].area_cm2) {
                                q[i] = cap[i].min((step * target[i] as f64).ceil() as u32);
                            }
                        }
                        if q != target && !candidates.contains(&q) {
                            candidates.push(q)
                        }
                    }
                }
                if let Some(estimate) = hint {
                    let active = std::array::from_fn::<_, 4, _>(|i| {
                        estimate[i] > units(self.limits[i][0].area_cm2)
                    });
                    for share_face in [false, true] {
                        let proposal = std::array::from_fn(|i| {
                            if active[i] || (share_face && active[i ^ 2]) {
                                cap[i]
                            } else {
                                target[i]
                            }
                        });
                        if proposal != target && !candidates.contains(&proposal) {
                            candidates.push(proposal)
                        }
                    }
                }
                if !candidates.contains(&cap) {
                    candidates.push(cap)
                }
                let Some(upper) = candidates.into_iter().find(|&q| self.trial(q, cracks)) else {
                    continue;
                };
                best = upper;
            }
            // First contract all groups together. Starting coordinate descent
            // from four saturated groups can leave an entire compression face
            // at its limit just to save one small area on the opposite face.
            if !feasible {
                let mut low = target;
                for _ in 0..8 {
                    let candidate = std::array::from_fn(|i| low[i] + (best[i] - low[i]) / 2);
                    if candidate == low {
                        break;
                    }
                    if self.trial(candidate, cracks) {
                        best = candidate
                    } else {
                        low = candidate
                    }
                }
            }
            // При равном приоритете групп первый спуск может оставить лишнюю
            // арматуру на второй оси. Начинаем оба спуска с одной раскладки.
            let start = best;
            let ordered = |mut order: [usize; 4]| {
                if let Some(guess) = hint {
                    order.sort_by_key(|&i| guess[i].saturating_sub(lower[i]));
                }
                order
            };
            let first = ordered([0, 1, 2, 3]);
            let second = ordered([2, 3, 0, 1]);
            let compare_axes = cracks && self.group.wall.is_none();
            let mut descend = |order: [usize; 4]| {
                let mut best = start;
                for j in (1..=depth).rev() {
                    for i in order {
                        let mut q = best;
                        q[i] = self.limits[i]
                            .iter()
                            .take(j)
                            .fold(0u32, |a, r| a.saturating_add(units(r.area_cm2)))
                            .max(lower[i]);
                        if q[i] < best[i] && self.trial(q, cracks) {
                            best = q
                        }
                    }
                }
                for i in order {
                    if lower[i] == best[i] {
                        continue;
                    }
                    let mut lo = lower[i];
                    let mut q = best;
                    q[i] = lo;
                    if self.trial(q, cracks) {
                        best = q;
                        continue;
                    }
                    while best[i] - lo > 1 {
                        q[i] = lo + (best[i] - lo) / 2;
                        if self.trial(q, cracks) {
                            best = q
                        } else {
                            lo = q[i]
                        }
                    }
                }
                best
            };
            best = descend(first);
            let active = |i: &usize| start[*i] > lower[*i];
            if compare_axes
                && first
                    .iter()
                    .filter(|&i| active(i))
                    .ne(second.iter().filter(|&i| active(i)))
            {
                let alternate = descend(second);
                let cost = |q: Units| q.into_iter().map(u64::from).sum::<u64>();
                if cost(alternate) < cost(best) {
                    best = alternate;
                }
            }
            return Ok(best);
        }
        let stage = if cracks {
            "трещиностойкости"
        } else {
            "прочности"
        };
        Err(format!(
            "Не найден вариант по {stage} в заданных пределах рядов. {}",
            self.last_error.take().unwrap_or_default()
        ))
    }
}

impl Shell {
    /// Try the outer row first. Add rows as necessary for strength, then cracking.
    /// The result is checked again with its actual row positions.
    pub fn design_rows(&self, demands: &[Demand], limits: &RowLayout) -> Result<RowDesign, String> {
        self.design_rows_with_background(demands, limits, [None; 4])
    }

    /// Size with independent crack-diameter thresholds for X−, X+, Y−, Y+.
    /// Background specifies a minimum mesh and a diameter threshold.
    pub fn design_rows_with_background(
        &self,
        demands: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
    ) -> Result<RowDesign, String> {
        self.design_rows_with_method(demands, limits, background, DesignMethod::Combined)
    }

    /// Research option. Both passes use the same crack law, including final verification.
    pub(crate) fn design_rows_study(
        &self,
        demands: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        study: RowStudy,
    ) -> Result<RowDesign, String> {
        let study = RowStudy {
            law: CrackLaw::FullTension,
            ..study
        };
        self.start_rows(demands, limits, background, study, |mut search, base| {
            let raw = search.raw;
            let strength = search.layout(base);
            let mut current = base;
            for _ in 0..12 {
                let rows = search.layout(current);
                if let Some(dir) = search.reject_active(&rows, base) {
                    if !search.add_cut(dir) {
                        break;
                    }
                    let Some(q) = search.supplement(current, dir.angle_rad) else {
                        break;
                    };
                    current = q;
                    continue;
                }
                let verification = self.check_rows_with_law(demands, &rows, study.law)?;
                if verification.passed() {
                    if study.joint && current != base {
                        return Ok(search.refine(self, demands, base, current, verification));
                    }
                    return Ok(RowDesign {
                        strength,
                        rows,
                        verification,
                    });
                }
                if verification.strength_failure.is_some() {
                    break;
                }
                let Some(critical) = verification.cracks.ok().and_then(|r| r.critical) else {
                    break;
                };
                let ci = raw
                    .iter()
                    .position(|c| c.id == critical.combination)
                    .unwrap();
                let key = (ci, critical.angle_rad);
                if search.critical.contains(&key) {
                    break;
                }
                search.critical.push(key);
                let Some(q) = search.supplement(current, critical.angle_rad) else {
                    break;
                };
                current = q;
            }
            // Inconclusive reduced envelope or a change of governing checks.
            let reduced = search.focused_fit(self, demands, base, current);
            search.critical.clear();
            let final_area = match reduced {
                Some(q) => q,
                None => search.fit(base, true, Some(current))?,
            };
            let rows = search.layout(final_area);
            let verification = self.check_rows_with_law(demands, &rows, study.law)?;
            if !verification.passed() {
                return Err("Не подтверждено итоговое многорядное сечение".into());
            }
            if study.joint && final_area != base {
                return Ok(search.refine(self, demands, base, final_area, verification));
            }
            Ok(RowDesign {
                strength,
                rows,
                verification,
            })
        })
    }

    fn start_rows<T>(
        &self,
        demands: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        study: RowStudy,
        finish: impl FnOnce(Search<'_>, Units) -> Result<T, String>,
    ) -> Result<T, String> {
        for (i, bg) in background.iter().enumerate() {
            if let Some(b) = bg {
                if !(6.0..=40.0).contains(&b.diameter_mm)
                    || !b.area_cm2.is_finite()
                    || units(b.area_cm2) == 0
                    || limits[i].first().is_none_or(|r| b.area_cm2 > r.area_cm2)
                {
                    return Err(format!("Проверьте фоновую сетку группы {}", i + 1));
                }
            }
        }
        // Positive infinity on the final row denotes no user cap.
        let unbounded = std::array::from_fn(|i| {
            limits[i]
                .last()
                .is_some_and(|r| r.area_cm2 == f64::INFINITY)
        });
        let mut bounded = limits.clone();
        for layer in &mut bounded {
            if let Some(row) = layer.last_mut() {
                if row.area_cm2 == f64::INFINITY {
                    row.area_cm2 = self.settings.maximum_area(self.thickness_mm);
                }
            }
        }
        let limits = &bounded;
        let (group, raw) = prepare_limits(self, limits, demands)?;
        let min = (group.settings.minimum_percent * group.h * 10. - 1e-8).ceil() as u32;
        if min == 0 || limits.iter().flatten().any(|r| units(r.area_cm2) == 0) {
            return Err("Проверьте пределы рядов с шагом 0,01 см²/м".into());
        }
        let mut search = Search {
            law: study.law,
            group: &group,
            raw: &raw,
            limits,
            background,
            last_error: None,
            active_fit: Vec::new(),
            critical: Vec::new(),
            unbounded,
        };
        let base = if let Some(a) = study.strength_seed {
            let q = a.map(units);
            if q.iter()
                .enumerate()
                .any(|(i, &v)| v < min || v > search.capacity(i))
                || !search.trial(q, false)
            {
                return Err("Недопустимый старт по прочности".into());
            }
            q
        } else {
            let seed = Shell {
                settings: group.settings,
                ..*self
            }
            .strength_proposal(demands)
            .ok();
            let start = seed
                .as_ref()
                .map(|p| p.strength_areas.unwrap_or(p.areas).map(units));

            search.fit([min; 4], false, start)?
        };
        finish(search, base)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sketch() -> RowLayout {
        let r = |cover_mm, diameter_mm, area_cm2| BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: Some(diameter_mm),
        };
        let outer = std::f64::consts::PI * 16.0_f64.powi(2) / 4. * 10. / 100.;
        [
            vec![r(48., 16., outer), r(98., 28., 100.)],
            vec![r(48., 16., outer), r(98., 28., 100.)],
            vec![r(70., 28., 100.)],
            vec![r(70., 28., 100.)],
        ]
    }
    #[test]
    fn all_eight_elevations_survive_inclined_projection() {
        let r: RowLayout = std::array::from_fn(|j| {
            vec![
                BarRow {
                    cover_mm: [56., 72., 88., 44.][j],
                    area_cm2: 20. + j as f64,
                    diameter_mm: None,
                },
                BarRow {
                    cover_mm: [122., 128., 158., 100.][j],
                    area_cm2: 6. + j as f64,
                    diameter_mm: None,
                },
            ]
        });
        let cut = ServiceRows::new(&r, 1100., std::f64::consts::FRAC_PI_4, 32.);
        assert_eq!(cut.split, 4);
        assert_eq!(cut.bars.len(), 8);
        let expected = [
            (10., -494.),
            (11., -462.),
            (3., -428.),
            (4., -392.),
            (11.5, 506.),
            (10.5, 478.),
            (4.5, 450.),
            (3.5, 422.),
        ];
        for ((a, z), (area, height)) in cut.bars.iter().zip(expected) {
            assert!((a - area).abs() < 1e-9 && (z - height).abs() < 1e-9);
        }
        let sec = Settings {
            concrete: 5,
            ..Default::default()
        }
        .section(1100., 56., 44., false);
        let [n, m] = sec.row_nm(-0.0002, -0.000004, &cut.bars, false);
        let mut exact = sec.row_nm(-0.0002, -0.000004, &[], false);
        for (area, height) in expected {
            let e = -0.0002 - 0.000004 * height;
            let f = 100. * area * (sec.steel(e) - sec.concrete(e, false));
            exact[0] += f;
            exact[1] -= f * height;
        }
        assert!((n - exact[0]).abs() < 1e-6 && (m - exact[1]).abs() < 1e-4);
        for theta in [0., std::f64::consts::FRAC_PI_2] {
            assert_eq!(ServiceRows::new(&r, 1100., theta, 32.).bars.len(), 4);
        }
    }

    #[test]
    fn inclined_strip_uses_current_tensile_rows_on_each_face() {
        let row = |a, c, d| BarRow {
            cover_mm: c,
            area_cm2: a,
            diameter_mm: Some(d),
        };
        let rows = [
            vec![row(10., 35., 12.), row(4., 100., 32.)],
            vec![row(6., 35., 20.)],
            vec![row(12., 35., 16.)],
            vec![row(8., 70., 28.)],
        ];
        let strip = ServiceRows::new(&rows, 300., std::f64::consts::FRAC_PI_4, 16.);
        // z=-50 is exactly neutral. Both rows at z=-115 contribute.
        let (a, d) = strip.tension(-50., -1.);
        assert!((a[0] - 11.).abs() < 1e-10 && a[1] == 0.);
        assert!((d[0] - 22. / (10. / 12. + 12. / 16.)).abs() < 1e-10 && d[1] == 0.);
        // The same layout at another load activates the second row too.
        let (a, d) = strip.tension(0., -1.);
        assert!((a[0] - 13.).abs() < 1e-10);
        assert!((d[0] - 26. / (10. / 12. + 12. / 16. + 4. / 32.)).abs() < 1e-10);
        let (_, d) = strip.tension(-100., 1.);
        assert!((d[1] - 20.).abs() < 1e-10 && d[0] == 0.);
    }
    #[test]
    fn face_specific_perimeters_use_exact_steel_and_angle() {
        let plan = sketch();
        let a = allocate(&plan, [3200, 1800, 1900, 2000]);
        let cap = 6.4 * std::f64::consts::PI;
        assert_eq!(a[0].len(), 2);
        assert_eq!(a[1].len(), 1);
        assert!((a[0][0].area_cm2 - cap).abs() < 1e-12);
        assert!((a[0][1].area_cm2 - (32. - cap)).abs() < 1e-12);
        for angle in [0., std::f64::consts::FRAC_PI_4, std::f64::consts::FRAC_PI_2] {
            let strip = ServiceRows::new(&a, 300., angle, 10.);
            let x = angle.cos().powi(2);
            let y = angle.sin().powi(2);
            let d1 = (32. * x + 19. * y) / ((cap / 16. + (32. - cap) / 28.) * x + 19. * y / 28.);
            let d2 = (18. * x + 20. * y) / (18. * x / 16. + 20. * y / 28.);
            assert!((strip.tension(0.001, 0.).1[0] - d1).abs() < 1e-10);
            assert!((strip.tension(0.001, 0.).1[1] - d2).abs() < 1e-10);
        }
        let edge = allocate(&plan, [2010, 2011, 300, 300]);
        assert_eq!(edge[0].len(), 1);
        assert_eq!(edge[1].len(), 2);
        assert!((edge[1][0].area_cm2 - cap).abs() < 1e-12);
    }
    #[test]
    fn shared_boundary_scan_preserves_each_ray() {
        let rows = allocate(&sketch(), [3550, 3800, 1210, 924]);
        let strip = ServiceRows::new(&rows, 300., 1.12, 28.);
        let sec = Settings {
            concrete: 5,
            ..Default::default()
        }
        .section(300., strip.cover[0], strip.cover[1], true);
        let mut grid = Vec::new();
        for n in [-3200., -150., 0., 160., 520.] {
            for m in [-114., -12., 0., 73., 125.] {
                let a = sec.row_crack_ray([n, m], &strip.bars, true, None);
                let b = sec.row_crack_ray([n, m], &strip.bars, true, Some(&mut grid));
                assert_eq!(
                    a.map(|q| [q.0, q.1.e, q.1.k]),
                    b.map(|q| [q.0, q.1.e, q.1.k])
                );
            }
        }
    }
    #[test]
    fn inclined_crack_maximum_can_be_between_integer_angles() {
        let shell = Shell::plate(
            1100.,
            Settings {
                concrete: 5,
                steel: 0,
                diameter_mm: 32.,
                minimum_percent: 0.1,
                acrcl: 0.3,
                acrcsh: 0.4,
                ..Default::default()
            },
        );
        let full = Forces {
            n: [3.7534, -58.273, 41.759].map(|v| v * 1.1 * 9.80665),
            m: [359.24, 496.61, -7.5353].map(|v| v * 9.80665),
        };
        let long = Forces {
            n: [3.1792, -54.458, 38.541].map(|v| v * 1.1 * 9.80665),
            m: [331.58, 458.51, -7.0082].map(|v| v * 9.80665),
        };
        let d = [Demand {
            id: 1,
            design: Forces::default(),
            design_long: Forces::default(),
            normative: full,
            normative_long: long,
        }];
        let cap = std::f64::consts::PI * 24.48;
        let row = |cover_mm, area_cm2| BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: None,
        };
        let rows = [
            vec![row(56., cap), row(122., 177.31 - cap)],
            vec![row(72., 11.)],
            vec![row(88., cap), row(158., 257.79 - cap)],
            vec![row(44., 11.)],
        ];
        let (group, cases) = prepare(&shell, &rows, &d).unwrap();
        let integer: Vec<_> = (0..180).map(|a| (a as f64).to_radians()).collect();
        let report = shell.check_rows(&d, &rows).unwrap();
        let trial = shell.feasible_trial(&d, &rows).unwrap();
        let (a, b) = (report.cracks.unwrap(), trial.cracks.unwrap());
        assert_eq!([a.crack_long, a.crack_short], [b.crack_long, b.crack_short]);
        let mut strict = shell;
        strict.settings.acrcl = 0.1;
        assert!(strict.feasible_trial(&d, &rows).is_none());
        assert!(
            strict
                .check_rows(&d, &rows)
                .unwrap()
                .cracks
                .unwrap()
                .criterion()
                > 1.
        );
        let normal = service(&group, &cases, &rows, &integer, false, CrackLaw::Sign).unwrap();
        let r = shell
            .check_rows_with_law(&d, &rows, CrackLaw::Sign)
            .unwrap()
            .cracks
            .unwrap();
        assert!(r.criterion() >= normal.criterion());
        // Independent dense scan of the physical layers. The previous fixture
        // used the centroid of each X/Y pair and gives a different stress field.
        let dense: Vec<_> = (0..18000).map(|i| (i as f64 / 100.).to_radians()).collect();
        let scan = service(&group, &cases, &rows, &dense, false, CrackLaw::Sign).unwrap();
        let angle = r.critical.unwrap().angle_rad.to_degrees();
        let grid_angle = scan.critical.unwrap().angle_rad.to_degrees();
        eprintln!(
            "refined {} angle {} fine {} angle {} integer {}",
            r.crack_long, angle, scan.crack_long, grid_angle, normal.crack_long
        );
        assert!((r.crack_long - scan.crack_long).abs() < 2e-5);
        assert!((angle - grid_angle).abs() < 0.03);
        assert!(r.criterion() > normal.criterion());
        let s = shell.study_widths(&d, &rows).unwrap();
        assert!((s.widths[0][0] - normal.crack_long).abs() < 1e-10);
        assert!(s.widths[1][0] < normal.crack_long);
        assert!(s.widths[3][0] >= normal.crack_long);
        assert!(s.elastic_complete);
        for law in [CrackLaw::FullTension, CrackLaw::Sign] {
            let adaptive = shell
                .check_rows_with_law(&d, &rows, law)
                .unwrap()
                .cracks
                .unwrap();
            let reference = service(&group, &cases, &rows, &dense, false, law).unwrap();
            eprintln!("{law:?} adaptive {adaptive:?} dense {reference:?}");
            assert!(adaptive.criterion() + 0.0001 >= reference.criterion());
            assert!(adaptive.crack_long + 0.00003 >= reference.crack_long);
            assert!(adaptive.crack_short + 0.00004 >= reference.crack_short);
        }
    }
}

#[cfg(test)]
mod reserve_tests;
