//! Wood–Armer and angular checks of projected rows.
use super::*;
mod peak;
pub(super) use peak::confirm as confirm_strength;
pub(crate) use peak::Tracker;
mod search;
pub(crate) use peak::governing;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WoodRule {
    Classic,
    Variable,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
pub enum DesignMethod {
    Classic,
    Variable,
    Angular,
    #[default]
    Combined,
}

/// A witness for the first failing check, or a non-governing feasible example.
/// sign = 0 denotes an inadmissible original axial strip. A failed search
/// for K is not a certificate of infeasibility.
#[derive(Clone, Copy, Debug)]
pub struct WoodLimit {
    pub combination: u64,
    pub sustained: bool,
    pub sign: i8,
    pub k: Option<f64>,
}
impl WoodLimit {
    pub fn passed(self) -> bool {
        self.k.is_some()
    }
}

struct Axis<'a> {
    factors: ConcreteFactors,
    sec: ndm::Section,
    bars: &'a [(f64, f64)],
}
impl Axis<'_> {
    fn capacity(&self, n: f64, sign: f64, duration: Duration) -> f64 {
        let mut sec = self.sec;
        duration.apply(&mut sec, self.factors);
        let h = sec.h;
        let dt = h - if sign > 0. { sec.ab } else { sec.at };
        let target = n * 1000.;
        // Outside mixed bending use the compression or tension boundary down
        // to zero curvature. An impossible axial force is a failed trial.
        if n > 0. || target < -sec.rb * h * 300. {
            let limit = if n > 0. {
                self.bars.iter().map(|r| r.0).sum::<f64>() * 100. * sec.rs
            } else {
                sec.row_nm(-0.002, 0., self.bars, false)[0]
            };
            if (target - limit) * n.signum() > 1e-6 {
                return f64::NEG_INFINITY;
            }
            let k0 = if n > 0. { 0.025 / dt } else { 0.0035 / h };
            let at = |v: f64| {
                let k = -sign * v;
                let [lo, hi] = sec.bounds(k, false);
                sec.row_nm(if n > 0. { hi } else { lo }, k, self.bars, false)
            };
            if (target - at(k0)[0]) * n.signum() > 0. {
                let (mut l, mut r) = (0., k0);
                for _ in 0..52 {
                    let v = (l + r) / 2.;
                    if (at(v)[0] - target) * n.signum() >= 0. {
                        l = v;
                    } else {
                        r = v;
                    }
                }
                let [force, m] = at(l);
                if (force - target).abs() >= 1e-4 {
                    return f64::NEG_INFINITY;
                }
                return sign * m / 1e6;
            }
        }
        let plane = |t: f64| {
            let (b, q, db, dq) = if t < 0. {
                let dq = 0.0285 / dt - 0.0035 / h;
                (0.0035, 0.0285 / dt + dq * t, 0., dq)
            } else {
                let b = 0.0035 * (1. - t);
                (b, (0.025 + b) / dt, -0.0035, -0.0035 / dt)
            };
            (q * h / 2. - b, -sign * q, dq * h / 2. - db, -sign * dq)
        };
        let (mut lo, mut hi) = (-1., 1.);
        let mut t = 0.;
        for _ in 0..55 {
            let (e, k, de, dk) = plane(t);
            let [f, m] = sec.row_nm(e, k, self.bars, false);
            let r = f - target;
            if r.abs() < 1e-6 {
                // A large axial force can shift the entire M interval to one side of zero.
                return sign * m / 1e6;
            }
            if r < 0. {
                lo = t;
            } else {
                hi = t;
            }
            let [i0, i1, _] = sec.tangent(e, k, self.bars, false);
            let next = t - r / (de * i0 + dk * i1);
            t = if next > lo && next < hi {
                next
            } else {
                (lo + hi) * 0.5
            };
        }
        f64::NEG_INFINITY
    }
}

struct Axes {
    factors: ConcreteFactors,
    strips: [StripRows; 2],
    sections: [ndm::Section; 2],
}
impl Axes {
    fn new(g: &Group, rows: &RowLayout) -> Self {
        let strips = std::array::from_fn(|i| {
            StripRows::new(rows, g.h, i as f64 * std::f64::consts::FRAC_PI_2)
        });
        let sections = std::array::from_fn(|i| strips[i].section(g, false));
        Self {
            factors: g.settings.concrete_factors,
            strips,
            sections,
        }
    }
    // Avoid repeated expensive failed equilibrium iterations when finding K.
    // Every accepted endpoint must also solve the original equilibrium equations.
    fn inside(&self, s: State, i: usize, t: f64) -> bool {
        let axis = Axis {
            factors: self.factors,
            sec: self.sections[i],
            bars: &self.strips[i].bars,
        };
        let [n, m] = shift(s.f, i, t);
        if crate::table::screening() {
            let mut sec = axis.sec;
            s.duration.apply(&mut sec, self.factors);
            if let Some(ok) = crate::table::classify(sec, axis.bars, [n, m]) {
                return ok;
            }
        }
        let sign = if m >= 0. { 1. } else { -1. };
        axis.capacity(n, sign, s.duration) >= m.abs() - 1e-8
            && axis.capacity(n, -sign, s.duration) >= -m.abs() - 1e-8
    }
    fn check(&self, s: State, i: usize, t: f64) -> bool {
        self.verify_strip(s, i, t, true)
    }
    fn verify_strip(&self, s: State, i: usize, t: f64, allow_table: bool) -> bool {
        let mut sec = self.sections[i];
        s.duration.apply(&mut sec, self.factors);
        let [n, m] = shift(s.f, i, t);
        if allow_table && crate::table::screening() {
            if let Some(ok) = crate::table::classify(sec, &self.strips[i].bars, [n, m]) {
                return ok;
            }
        }
        sec.row_equilibrium([n, m], &self.strips[i].bars, false, None)
            .is_some()
    }
    fn trial(&self, s: State, rule: WoodRule) -> WoodLimit {
        let result = |sign, k| WoodLimit {
            combination: s.id,
            sustained: s.duration == Duration::Sustained,
            sign,
            k,
        };
        if !self.check(s, 0, 0.) || !self.check(s, 1, 0.) {
            return result(0, None);
        }
        if s.f.n[2] == 0. && s.f.m[2] == 0. {
            return result(0, Some(1.));
        }
        let mut witness = result(0, Some(1.));
        for sign in [-1, 1] {
            let k = admissible(rule, |i, u| self.inside(s, i, sign as f64 * u)).and_then(|k| {
                let t = sign as f64;
                let x_ok = self.check(s, 0, t * k);
                if x_ok && self.check(s, 1, t / k) {
                    return Some(k);
                }
                if rule == WoodRule::Classic {
                    return None;
                }
                // A failed solve at the first interior point need not rule out
                // the interval. Use both actual strip solves to steer bisection.
                // Validate the returned reciprocal pair with exactly the same
                // floating-point operations used in the final check.
                let direct = |i, u| self.verify_strip(s, i, t * u, false);
                // The failed strip at the original trial has already been solved.
                // Keep screening impossible probes, especially for 1/u >> 1.
                let rejected = if x_ok { (1, 1. / k) } else { (0, k) };
                admissible(rule, |axis, u| {
                    (axis, u) != rejected && self.inside(s, axis, t * u) && direct(axis, u)
                })
                .filter(|&v| v.is_finite() && v > 0. && direct(0, v) && direct(1, 1. / v))
            });
            if k.is_none() {
                return result(sign, None);
            }
            if k != Some(1.) || witness.sign == 0 {
                witness = result(sign, k);
            }
        }
        witness
    }
}

fn shift(f: Forces, i: usize, t: f64) -> [f64; 2] {
    [f.n[i] + t * f.n[2], f.m[i] + t * f.m[2]]
}

// For each sign test both endpoints (X + k*XY, Y + XY/k). With zero
// twist this is still a membrane check. With Nxy=0 this reduces to Wood.
// Search in u=min(k,1/k); only an explicitly verified pair is accepted.
fn admissible(rule: WoodRule, mut ok: impl FnMut(usize, f64) -> bool) -> Option<f64> {
    let x = ok(0, 1.);
    if rule == WoodRule::Classic && !x {
        return None;
    }
    let y = ok(1, 1.);
    if x && y {
        return Some(1.);
    }
    if rule == WoodRule::Classic || (!x && !y) {
        return None;
    }
    let weak = usize::from(x);
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..32 {
        let u = (lo + hi) * 0.5;
        let a = ok(weak, u);
        let b = ok(1 - weak, 1. / u);
        match (a, b) {
            (true, true) => return Some(if weak == 0 { u } else { 1. / u }),
            (false, false) => return None,
            (false, true) => hi = u,
            (true, false) => lo = u,
        }
    }
    None
}

#[derive(Clone, Copy)]
struct State {
    id: u64,
    f: Forces,
    duration: Duration,
}
fn states(cases: &[Combined]) -> Vec<State> {
    nonzero_strength(cases)
        .into_iter()
        .map(|(id, f, duration)| State { id, f, duration })
        .collect()
}

#[derive(Clone, Copy)]
enum Cut {
    Axis(usize),
    Local(usize, usize),
    Refined(Direction),
}

fn wall_states(cases: &[Combined]) -> Vec<State> {
    cases
        .iter()
        .flat_map(|c| {
            // A zero tensor remains zero under wall amplification. Do not
            // deduplicate nonzero states: cuts retain their indices across trials.
            c.strength(0)
                .filter(|(f, _)| f.n != [0.; 3] || f.m != [0.; 3])
                .map(move |(f, duration)| State {
                    id: c.id,
                    f,
                    duration,
                })
        })
        .collect()
}
struct Checks<'a> {
    early: bool,
    g: &'a Group,
    cases: &'a [Combined],
    data: &'a [State],
    rule: Option<WoodRule>,
    active: Vec<Cut>,
    maxima: Vec<Option<usize>>,
}
fn passes_direction(g: &Group, rows: &RowLayout, data: &[State], dir: Direction) -> bool {
    let a = dir.angle_rad;
    let strip = StripRows::new(rows, g.h, a);
    data.iter().filter(|s| s.id == dir.combination).all(|s| {
        let mut sec = strip.section(g, false);
        s.duration.apply(&mut sec, g.settings.concrete_factors);
        sec.row_equilibrium(s.f.angle(a), &strip.bars, false, None)
            .is_some()
    })
}
impl Shell {
    pub(crate) fn trial_direction(
        &self,
        d: &[Demand],
        rows: &RowLayout,
        dir: Direction,
    ) -> Result<bool, String> {
        let (g, raw) = prepare(self, rows, d)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        Ok(passes_direction(&g, rows, &states(&cases), dir))
    }
}
impl Checks<'_> {
    // Уточнённая проверка может обнаружить отказ между целыми градусами.
    // Проверяем найденное направление и на следующих пробах, каждый раз
    // с новыми привязками и действующими усилиями данного сочетания.
    fn checked_trial(&mut self, rows: &RowLayout, full: bool, confirm: bool) -> bool {
        if !self.test(rows, full) {
            return false;
        }
        if !full || !confirm {
            return true;
        }
        if let Some(dir) = peak::confirm_trial(self.early, self.g, self.cases, rows) {
            self.active.push(Cut::Refined(dir));
            return false;
        }
        true
    }
    // Keep raw cases for subsequent trials. The list is indexed by state,
    // including the reverse eccentricity branch, without deduplication.
    fn trial_rows(&mut self, rows: &RowLayout) -> bool {
        if self.g.wall.is_none() {
            return self.test(rows, true);
        }
        let Ok((cases, _)) = actions(self.g, self.cases, rows) else {
            return false;
        };
        let data = wall_states(&cases);
        if data.len() != self.data.len() {
            return false;
        }
        let mut current = Checks {
            early: self.early,
            g: self.g,
            cases: &cases,
            data: &data,
            rule: self.rule,
            active: std::mem::take(&mut self.active),
            maxima: std::mem::take(&mut self.maxima),
        };
        let ok = current.test(rows, true);
        self.active = current.active;
        self.maxima = current.maxima;
        ok
    }

    fn test(&mut self, rows: &RowLayout, full: bool) -> bool {
        if !fits(rows, self.g.h) {
            return false;
        }
        let axes = self.rule.map(|_| Axes::new(self.g, rows));
        let wa = |i: usize| {
            axes.as_ref()
                .unwrap()
                .trial(self.data[i], self.rule.unwrap())
                .passed()
        };
        for &cut in self.active.iter().rev() {
            let pass = match cut {
                Cut::Axis(i) => wa(i),
                Cut::Refined(dir) => passes_direction(self.g, rows, self.data, dir),
                Cut::Local(i, j) => {
                    let a = (j as f64).to_radians();
                    let strip = StripRows::new(rows, self.g.h, a);
                    let mut sec = strip.section(self.g, false);
                    self.data[i]
                        .duration
                        .apply(&mut sec, self.g.settings.concrete_factors);
                    sec.row_equilibrium(self.data[i].f.angle(a), &strip.bars, false, None)
                        .is_some()
                }
            };
            if !pass {
                return false;
            }
        }
        if !full {
            return true;
        }
        if axes.is_some() {
            for i in 0..self.data.len() {
                if !wa(i) {
                    self.active.push(Cut::Axis(i));
                    return false;
                }
            }
        }
        if !self.maxima.is_empty() {
            if let Some((i, j)) = peak::check(self.g, rows, self.data, self.early, &mut self.maxima)
            {
                self.active.push(Cut::Local(i, j));
                return false;
            }
        }
        true
    }
}

// A common scalar search with cuts. Trials rejected by a previously failed
// check cannot be feasible. Every accepted layout passes the entire envelope.
fn reduce(mut hi: u32, mut test: impl FnMut(u32, bool) -> bool) -> u32 {
    let mut lo = 0;
    while lo < hi {
        let mut r = hi;
        while lo < r {
            let m = lo + (r - lo) / 2;
            if test(m, false) {
                r = m
            } else {
                lo = m + 1
            }
        }
        if lo == hi || test(lo, true) {
            hi = lo;
            break;
        }
        lo += 1;
    }
    hi
}

fn optimize(
    lower: Units,
    cap: Units,
    start: Units,
    mut test: impl FnMut(Units, bool) -> bool,
) -> Result<Units, String> {
    if test(lower, true) {
        return Ok(lower);
    }
    let mut q = std::array::from_fn(|i| start[i].clamp(lower[i], cap[i]));
    while !test(q, true) {
        let next = std::array::from_fn(|i| ((q[i] as u64 * 5).div_ceil(4) as u32).min(cap[i]));
        if next == q {
            return Err("Нет подтверждённой раскладки в заданных пределах".into());
        }
        q = next;
    }
    let range: Units = std::array::from_fn(|i| q[i] - lower[i]);
    let steps = *range.iter().max().unwrap();
    if steps > 0 {
        let mix = |n: u32| {
            std::array::from_fn(|i| {
                lower[i] + (n as u64 * range[i] as u64).div_ceil(steps as u64) as u32
            })
        };
        q = mix(reduce(steps, |n, full| test(mix(n), full)));
    }
    for i in 0..4 {
        if q[i] == lower[i] {
            continue;
        }
        let tweak = |n| {
            let mut t = q;
            t[i] = lower[i] + n;
            t
        };
        let n = reduce(q[i] - lower[i], |n, full| test(tweak(n), full));
        q = tweak(n);
    }
    Ok(q)
}
impl Shell {
    pub fn wood_limit(
        &self,
        d: &[Demand],
        rows: &RowLayout,
        rule: WoodRule,
    ) -> Result<Option<WoodLimit>, String> {
        let (g, raw) = prepare(self, rows, d)?;
        let (c, _) = actions(&g, &raw, rows)?;
        let axes = Axes::new(&g, rows);
        let mut result = None;
        for s in states(&c) {
            let hit = axes.trial(s, rule);
            if !hit.passed() {
                return Ok(Some(hit));
            }
            if result.is_none() || hit.k != Some(1.) {
                result = Some(hit);
            }
        }
        Ok(result)
    }
    /// Find a feasible layout before joint refinement.
    pub(crate) fn initial_strength(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        bg: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<RowLayout, String> {
        let max = self.settings.maximum_area(self.thickness_mm);
        let mut bounded = limits.clone();
        for (i, layer) in bounded.iter_mut().enumerate() {
            if let Some(r) = layer.last_mut() {
                if r.area_cm2 == f64::INFINITY {
                    r.area_cm2 = max
                }
            }
            if let Some(b) = bg[i] {
                if !(6.0..=40.).contains(&b.diameter_mm)
                    || !b.area_cm2.is_finite()
                    || units(b.area_cm2) == 0
                    || layer.first().is_none_or(|r| r.area_cm2 < b.area_cm2)
                {
                    return Err("Проверьте фон".into());
                }
            }
        }
        let (g, c) = prepare_limits(self, &bounded, d)?;
        let data = states(&c);
        let lower = (g.settings.minimum_percent * g.h * 10. - 1e-8).ceil() as u32;
        let cap: Units = std::array::from_fn(|i| {
            units(bounded[i].iter().map(|r| r.area_cm2).sum::<f64>().min(max))
        });
        if lower == 0 || cap.iter().any(|&v| v < lower) {
            return Err("Проверьте ограничения рядов".into());
        }
        let make = |q| {
            let mut rows = allocate_capped(&bounded, q, max);
            apply_background(&mut rows, bg);
            rows
        };
        let mut initial = [lower; 4];
        // Same uncoupled starting estimate for all independent searches.
        // No K or angular result is used here.
        for s in &data {
            for j in 0..4 {
                let sign = if j % 2 == 0 { 1. } else { -1. };
                let n = s.f.n[j / 2] * 500.;
                let m = sign * s.f.m[j / 2] * 1e6 / (0.9 * (g.h - bounded[j][0].cover_mm));
                initial[j] = initial[j].max(((n + m) / STEEL[g.settings.steel].1).ceil() as u32);
            }
        }
        let solve = |rule: Option<WoodRule>, angles: bool, start: Units| {
            let mut checks = Checks {
                early: self.early_angles(method),
                g: &g,
                cases: &c,
                data: &data,
                rule,
                active: vec![],
                maxima: if angles {
                    vec![None; data.len()]
                } else {
                    Vec::new()
                },
            };
            let confirm = angles && !crate::table::screening();
            optimize([lower; 4], cap, start, |q, full| {
                let rows = make(q);
                if g.wall.is_none() {
                    return checks.checked_trial(&rows, full, confirm);
                }
                let Ok((cases, _)) = actions(&g, &c, &rows) else {
                    return false;
                };
                let adjusted = wall_states(&cases);
                if angles {
                    checks.maxima.resize(adjusted.len(), None);
                }
                let mut current = Checks {
                    early: self.early_angles(method),
                    g: &g,
                    cases: &cases,
                    data: &adjusted,
                    rule,
                    active: std::mem::take(&mut checks.active),
                    maxima: std::mem::take(&mut checks.maxima),
                };
                let ok = current.checked_trial(&rows, full, confirm);
                checks.active = current.active;
                checks.maxima = current.maxima;
                ok
            })
        };
        use DesignMethod::*;
        let q = match method {
            Classic => solve(Some(WoodRule::Classic), false, initial)?,
            Variable => solve(Some(WoodRule::Variable), false, initial)?,
            Angular => solve(None, true, initial).or_else(|err| {
                // Сначала даём обычному поиску повториться без табличного отсева.
                // Если и он исчерпан, меняем пропорции старта по одной группе.
                // Иначе рост всех четырёх площадей может обойти допустимую точку.
                if crate::table::screening() {
                    return Err(err);
                }
                let mut best: Option<Units> = None;
                for i in 0..4 {
                    let mut start = initial;
                    if start[i] >= cap[i] {
                        continue;
                    }
                    start[i] = (start[i] + start[i].div_ceil(4)).min(cap[i]);
                    if let Ok(q) = solve(None, true, start) {
                        if best.is_none_or(|b| q.iter().sum::<u32>() < b.iter().sum::<u32>()) {
                            best = Some(q);
                        }
                    }
                }
                best.ok_or(err)
            })?,
            Combined => solve(Some(WoodRule::Variable), true, initial)?,
        };
        Ok(make(q))
    }
    pub(crate) fn joint_pass(
        &self,
        method: DesignMethod,
        d: &[Demand],
        limits: &RowLayout,
        bg: [Option<Background>; 4],
        previous: &RowLayout,
        radii: &[f64],
    ) -> Result<RowLayout, String> {
        let max = self.settings.maximum_area(self.thickness_mm);
        let mut bounded = limits.clone();
        for (i, layer) in bounded.iter_mut().enumerate() {
            if let Some(r) = layer.last_mut() {
                if r.area_cm2 == f64::INFINITY {
                    r.area_cm2 = max
                }
            }
            if let Some(b) = bg[i] {
                if !(6.0..=40.).contains(&b.diameter_mm)
                    || !b.area_cm2.is_finite()
                    || units(b.area_cm2) == 0
                    || layer.first().is_none_or(|r| r.area_cm2 < b.area_cm2)
                {
                    return Err("Проверьте фон".into());
                }
            }
        }
        let (g, c) = prepare_limits(self, &bounded, d)?;
        let (starting, _) = actions(&g, &c, previous)?;
        let data = if g.wall.is_some() {
            wall_states(&starting)
        } else {
            states(&starting)
        };
        let lower = (g.settings.minimum_percent * g.h * 10. - 1e-8).ceil() as u32;
        let cap: Units = std::array::from_fn(|i| {
            units(bounded[i].iter().map(|r| r.area_cm2).sum::<f64>().min(max))
        });
        if lower == 0 || cap.iter().any(|&v| v < lower) {
            return Err("Проверьте ограничения рядов".into());
        }
        let make = |q| {
            let mut rows = allocate_capped(&bounded, q, max);
            apply_background(&mut rows, bg);
            rows
        };
        let seed =
            std::array::from_fn(|j| units(previous[j].iter().map(|r| r.area_cm2).sum()).max(lower));
        let mut checks = Checks {
            early: self.early_angles(method),
            g: &g,
            cases: &c,
            data: &data,
            rule: Some(WoodRule::Variable),
            active: vec![],
            maxima: vec![None; data.len()],
        };
        let result = search::improve(&mut checks, &bounded, [lower; 4], cap, seed, make, radii);
        Ok(if result == seed {
            previous.clone()
        } else {
            make(result)
        })
    }
}
impl Shell {
    /// SLS recovery for Wood-only trials in which the initial bars fail
    /// to equilibrate an inclined service strip. The supplied demands must
    /// contain service actions only. Recheck ULS separately after recovery.
    pub(crate) fn wood_service_recovery(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        bg: [Option<Background>; 4],
        seed: [f64; 4],
    ) -> Result<RowLayout, String> {
        if d.iter().any(|c| {
            [c.design, c.design_long]
                .iter()
                .any(|f| f.m != [0.; 3] || f.n != [0.; 3])
        }) {
            return Err("Только нормативные усилия плиты".into());
        }
        let study = RowStudy {
            law: CrackLaw::FullTension,
            joint: true,
            strength_seed: Some(seed),
        };
        self.start_rows(d, limits, bg, study, |mut search, mut q| {
            for _ in 0..32 {
                let rows = search.layout(q);
                let mut first = None;
                let mut worst = 1.;
                let mut governing = None;
                // Sample failed strips as well as regular finite crack maxima.
                // Use a central failed angle to avoid repeatedly moving just
                // beyond the edge of an interval without equilibrium.
                for (ci, c) in search.raw.iter().enumerate() {
                    if [c.norm[0], c.long[0]]
                        .iter()
                        .all(|f| f.n == [0.; 3] && f.m == [0.; 3])
                    {
                        continue;
                    }
                    match angular::scan_case(search.group, c, &rows, study.law) {
                        Err((a, _)) => {
                            first = Some((ci, a));
                            break;
                        }
                        Ok(r) if r.utilization > worst => {
                            if let Some(direction) = r.critical {
                                worst = r.utilization;
                                governing = Some((ci, direction.angle_rad));
                            }
                        }
                        _ => {}
                    }
                }
                let Some(key) = first.or(governing) else {
                    // A failed fractional angle may have no finite crack
                    // utilization. Increase areas slightly and repeat the
                    // complete refined scan, never treating an error as zero.
                    let start = q;
                    for inc in [
                        0., 0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.2, 0.5,
                        1.,
                    ] {
                        let trial = std::array::from_fn(|j| {
                            ((start[j] as f64 * (1. + inc)).ceil() as u32).min(search.capacity(j))
                        });
                        let candidate = search.layout(trial);
                        if self
                            .check_rows_with_law(d, &candidate, study.law)
                            .is_ok_and(|v| v.passed())
                        {
                            return Ok(candidate);
                        }
                    }
                    break;
                };
                if search.critical.contains(&key) {
                    break;
                }
                search.critical.push(key);
                let Some(next) = search.supplement(q, key.1) else {
                    break;
                };
                if next == q {
                    break;
                }
                q = next;
            }
            Err("Не восстановлено равновесие при нормативных воздействиях".into())
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> (Shell, RowLayout, Demand) {
        let s = Shell::plate(
            500.,
            Settings {
                concrete: 5,
                steel: 0,
                ..Default::default()
            },
        );
        let r: RowLayout = std::array::from_fn(|j| {
            vec![BarRow {
                cover_mm: 50.,
                area_cm2: 12. + j as f64,
                diameter_mm: Some(16.),
            }]
        });
        let d = Demand {
            id: 9,
            design: Forces {
                n: [0.; 3],
                m: [1., 0., 0.],
            },
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        };
        (s, r, d)
    }

    #[test]
    fn one_and_two_rows_bracket_equilibrium_boundary() {
        let (s, mut rows, d) = fixture();
        for count in 1..=2 {
            if count == 2 {
                rows[0].push(BarRow {
                    cover_mm: 108.,
                    area_cm2: 14.,
                    diameter_mm: Some(28.),
                });
            }
            let (g, _) = prepare(&s, &rows, &[d]).unwrap();
            let strip = StripRows::new(&rows, g.h, 0.);
            let axis = Axis {
                factors: g.settings.concrete_factors,
                sec: strip.section(&g, false),
                bars: &strip.bars,
            };
            for n in [-4200., -200., 0., 300.] {
                for sign in [1., -1.] {
                    for duration in [Duration::Sustained, Duration::Short] {
                        let m = axis.capacity(n, sign, duration);
                        assert!(m.is_finite() && m > 0.);
                        let mut sec = axis.sec;
                        duration.apply(&mut sec, axis.factors);
                        let ok = |r: f64| {
                            sec.row_equilibrium([n, sign * m * r], axis.bars, false, None)
                                .is_some()
                        };
                        assert!(
                            ok(0.999) && !ok(1.001),
                            "{count} {sign} {duration:?} {n} {m}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn shifts_keep_shear_and_twist_coupled() {
        let f = Forces {
            n: [1., 2., 3.],
            m: [4., 5., -6.],
        };
        assert_eq!(shift(f, 0, 2.), [7., -8.]);
        assert_eq!(shift(f, 1, -0.5), [0.5, 8.]);
        for s in [-1., 1.] {
            let x = shift(f, 0, s);
            let y = shift(f, 1, s);
            let projected = f.angle(s * std::f64::consts::FRAC_PI_4);
            for i in 0..2 {
                assert!(((x[i] + y[i]) * 0.5 - projected[i]).abs() < 1e-10)
            }
        }
    }

    #[test]
    fn continuous_reciprocal_search() {
        let ok = |rule, rx, ry| admissible(rule, |i, t| t * 10. <= if i == 0 { rx } else { ry });
        assert_eq!(ok(WoodRule::Classic, 5., 20.), None);
        assert_eq!(ok(WoodRule::Classic, 10., 10.), Some(1.));
        assert_eq!(ok(WoodRule::Variable, 5., 20.), Some(0.5));
        assert_eq!(ok(WoodRule::Variable, 20., 5.), Some(2.));
        assert_eq!(ok(WoodRule::Variable, 4.99, 20.), None);
    }

    #[test]
    fn pure_shear_cannot_pass_at_minimum() {
        let (s, _, mut d) = fixture();
        let plan = std::array::from_fn(|_| {
            vec![BarRow {
                cover_mm: 50.,
                area_cm2: f64::INFINITY,
                diameter_mm: Some(16.),
            }]
        });
        d.design = Forces {
            n: [0., 0., 850.],
            m: [0.; 3],
        };
        let loads = [d];
        let a = s
            .initial_strength(&loads, &plan, [None; 4], DesignMethod::Classic)
            .unwrap();
        let min = s.settings.minimum_percent * s.thickness_mm / 10.;
        assert!(totals(&a).iter().sum::<f64>() > 4. * min);
        let base = allocate(&plan, [units(min); 4]);
        for rule in [WoodRule::Classic, WoodRule::Variable] {
            assert!(!s.wood_limit(&loads, &base, rule).unwrap().unwrap().passed());
            assert!(s.wood_limit(&loads, &a, rule).unwrap().unwrap().passed());
        }
        for method in [DesignMethod::Angular, DesignMethod::Combined] {
            let q = s
                .initial_strength(&loads, &plan, [None; 4], method)
                .unwrap();
            let hit = s.check_rows(&loads, &q).unwrap().strength_failure;
            assert!(
                hit.is_none(),
                "{method:?} {:?} {:?}",
                totals(&q),
                hit.map(|d| d.angle_rad.to_degrees())
            );
        }
    }
    #[test]
    fn recover_service_equilibrium_without_changing_the_wood_floor() {
        let (s, _, mut d) = fixture();
        d.design = Forces::default();
        d.normative = Forces {
            n: [0., 0., 1400.],
            m: [0.; 3],
        };
        d.normative_long = d.normative;
        let loads = [d];
        let plan = std::array::from_fn(|_| {
            vec![BarRow {
                cover_mm: 50.,
                area_cm2: f64::INFINITY,
                diameter_mm: Some(16.),
            }]
        });
        let seed = s
            .initial_strength(&loads, &plan, [None; 4], DesignMethod::Classic)
            .unwrap();
        let a = totals(&seed);
        assert!(!s
            .check_rows_with_law(&loads, &seed, CrackLaw::FullTension)
            .is_ok_and(|v| v.passed()));
        let recovered = s
            .wood_service_recovery(&loads, &plan, [None; 4], a)
            .unwrap();
        assert!(totals(&recovered).iter().zip(a).all(|(&x, base)| x >= base));
        assert!(s
            .check_rows_with_law(&loads, &recovered, CrackLaw::FullTension)
            .unwrap()
            .passed());
    }
}
