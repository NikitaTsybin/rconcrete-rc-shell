//! Serviceability top-up with a fixed strength floor.
use super::*;

#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub enum CrackLaw {
    /// Smooth transition based on the strains at both faces.
    #[default]
    FullTension,
    /// Previous rule, for comparisons only.
    #[cfg(test)]
    Sign,
}
#[derive(Debug, Default, Copy, Clone)]
pub struct RowStudy {
    pub law: CrackLaw,
    pub joint: bool,
    /// Previously sized areas in cm²/m. A seed must satisfy strength again.
    pub strength_seed: Option<[f64; 4]>,
}

#[cfg(test)]
pub(super) fn factor([n, m]: [f64; 2], h: f64) -> f64 {
    if n <= 0. {
        return 1.;
    }
    1. + 0.2 * n / (n + 6000. * m.abs() / h)
}

impl Search<'_> {
    pub(super) fn capacity(&self, i: usize) -> u32 {
        units(self.limits[i].iter().map(|r| r.area_cm2).sum())
            .min(units(self.group.settings.maximum_area(self.group.h)))
    }

    // Use the governing load-angle pairs as cuts. Every proposal that can
    // replace the incumbent must also pass the entire force envelope.
    pub(super) fn refine(
        &mut self,
        shell: &Shell,
        d: &[Demand],
        base: Units,
        current: Units,
        verified: Verification,
    ) -> RowDesign {
        self.refine_inner(shell, d, base, current, verified, false)
    }
    fn refine_inner(
        &mut self,
        shell: &Shell,
        d: &[Demand],
        base: Units,
        mut current: Units,
        mut verified: Verification,
        working: bool,
    ) -> RowDesign {
        let limits: Units = std::array::from_fn(|i| self.capacity(i));
        for _ in 0..8 {
            if let Ok(r) = &verified.cracks {
                if let Some(k) = r.critical {
                    self.add_cut(k);
                }
            }
            if self.critical.is_empty() {
                break;
            }
            let mut candidate = current;
            for i in 0..4 {
                let other = i ^ 2;
                let available = current[i] - base[i];
                if available == 0 {
                    continue;
                }
                let mut deltas = vec![
                    available,
                    available / 2,
                    available / 4,
                    available / 8,
                    available / 16,
                    available / 32,
                ];
                for stop in [
                    self.background[i].map(|b| units(b.area_cm2)),
                    Some(units(self.limits[i][0].area_cm2)),
                ]
                .into_iter()
                .flatten()
                {
                    if stop >= base[i] && stop < current[i] {
                        deltas.push(current[i] - stop)
                    }
                }
                deltas.sort_unstable();
                deltas.dedup();
                for remove in deltas.into_iter().rev() {
                    let gain = current.iter().sum::<u32>() - candidate.iter().sum::<u32>();
                    if remove <= gain {
                        continue;
                    }
                    let mut q = current;
                    q[i] -= remove;
                    let mut hi = (remove - gain - 1).min(limits[other] - current[other]);
                    q[other] += hi;
                    if !self.trial(q, true) {
                        continue;
                    }
                    let mut lo = 0;
                    while hi > lo {
                        let mid = lo + (hi - lo) / 2;
                        q[other] = current[other] + mid;
                        if self.trial(q, true) {
                            hi = mid
                        } else {
                            lo = mid + 1
                        }
                    }
                    q[other] = current[other] + hi;
                    candidate = q;
                    if hi == 0 {
                        break;
                    }
                }
            }
            if candidate == current {
                break;
            }
            let rows = self.layout(candidate);
            let old = totals(&self.layout(current)).iter().sum::<f64>();
            if totals(&rows).iter().sum::<f64>() >= old - 1e-9 {
                break;
            }
            if working {
                if let Some(r) = self.working_report(base, &rows) {
                    if r.criterion() <= 1. + 1e-8 {
                        current = candidate;
                        verified.cracks = Ok(r);
                        continue;
                    }
                    if r.critical.is_some_and(|k| self.add_cut(k)) {
                        continue;
                    }
                    break;
                }
            }
            // Reject only on a witnessed violation. A proposal not rejected
            // by the working set always goes through full verification.
            if !working {
                if let Some(k) = self.violation(base, &rows) {
                    if !self.add_cut(k) {
                        break;
                    }
                    continue;
                }
            }
            let Ok(v) = shell.check_rows_with_law(d, &rows, self.law) else {
                break;
            };
            if v.passed() {
                current = candidate;
                verified = v;
                continue;
            }
            let Some(k) = v.cracks.ok().and_then(|r| r.critical) else {
                break;
            };
            if !self.add_cut(k) {
                break;
            }
        }
        RowDesign {
            strength: self.layout(base),
            rows: self.layout(current),
            verification: verified,
        }
    }
    pub(super) fn add_cut(&mut self, k: Direction) -> bool {
        let Some(i) = self.raw.iter().position(|q| q.id == k.combination) else {
            return false;
        };
        let key = (i, k.angle_rad);
        if self.critical.contains(&key) {
            return false;
        }
        self.critical.push(key);
        true
    }
}

#[cfg(test)]
/// Width envelopes [long, short] in mm. Each column varies one term only.
/// Order: reference, blended phi3, phi3=1, psi=1, ray psi, lower spacing,
/// cracked elastic stress with the reference psi. No design uses a probe value.
#[derive(Clone, Debug, Default)]
pub struct WidthStudy {
    pub widths: [[f64; 2]; 7],
    pub elastic_complete: bool,
    pub strength_failure: Option<Direction>,
}
#[cfg(test)]
impl Shell {
    pub fn study_widths(&self, d: &[Demand], rows: &RowLayout) -> Result<WidthStudy, String> {
        let (g, raw) = prepare(self, rows, d)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        let angles = adaptive_angles(&g, &cases);
        let mut report = WidthStudy {
            strength_failure: strength(&g, &cases, rows, &angles),
            elastic_complete: true,
            ..Default::default()
        };
        for angle in angles {
            let strip = ServiceRows::new(rows, g.h, angle, g.settings.diameter_mm);
            let mut grid = vec![];
            let mut a = vec![[0.; 7]; strip.bars.len()];
            let mut b = a.clone();
            for c in &cases {
                let full = c.norm[0].angle(angle);
                let long = c.long[0].angle(angle);
                if full == [0.; 2] && long == [0.; 2] {
                    continue;
                }
                a.fill([0.; 7]);
                strip.widths(&g, full, &mut grid, CrackLaw::Sign, Some(&mut a))?;
                if long == full {
                    b.copy_from_slice(&a)
                } else {
                    b.fill([0.; 7]);
                    strip.widths(&g, long, &mut grid, CrackLaw::Sign, Some(&mut b))?;
                }
                for (x, y) in a.iter().zip(&b) {
                    for (i, w) in report.widths.iter_mut().enumerate() {
                        if !x[i].is_finite() || !y[i].is_finite() {
                            if i == 6 {
                                report.elastic_complete = false;
                                continue;
                            }
                            return Err("Некорректный результат пробы трещин".into());
                        }
                        w[0] = w[0].max(1.4 * y[i]);
                        w[1] = w[1].max(x[i] + 0.4 * y[i]);
                    }
                }
            }
        }
        Ok(report)
    }
}

// Cracked elastic control section, reduced concrete modulus. Integrate the
// compressive block directly in normalized depth u = z/h. Steel removes the
// same concrete area. Iterate the neutral axis, checking both resultants.
#[cfg(test)]
pub(super) fn elastic(
    sec: &ndm::Section,
    bars: &[(f64, f64)],
    load: [f64; 2],
    state: ndm::State,
) -> Option<(f64, f64)> {
    let h = sec.h;
    let ec = sec.rb / 0.0015;
    let (mut e, mut k) = (state.e, state.k * h);
    let (n, m) = (load[0] * 1000., -load[1] * 1e6 / h);
    for _ in 0..12 {
        let neutral = if k == 0. {
            0.
        } else {
            (-e / k).clamp(-0.5, 0.5)
        };
        let (lo, hi) = if k < 0. {
            (neutral, 0.5)
        } else if k > 0. {
            (-0.5, neutral)
        } else if e < 0. {
            (-0.5, 0.5)
        } else {
            (0., 0.)
        };
        let w = ec * 1000. * h;
        let mut a = w * (hi - lo);
        let mut b = w * (hi * hi - lo * lo) / 2.;
        let mut c = w * (hi.powi(3) - lo.powi(3)) / 3.;
        for &(area, z) in bars {
            let u = z / h;
            let stiff = area * 100. * (200000. - if e + k * u < 0. { ec } else { 0. });
            a += stiff;
            b += stiff * u;
            c += stiff * u * u;
        }
        if (a * e + b * k - n).abs() + (b * e + c * k - m).abs() <= 1e-8 * (1. + n.abs() + m.abs())
        {
            return Some((e, k / h));
        }
        let det = a * c - b * b;
        if det <= 0. {
            return None;
        }
        e = (n * c - m * b) / det;
        k = (m * a - n * b) / det
    }
    None
}

// N(theta) = a + b cos(2 theta) + t sin(2 theta). Include both one-sided
// values. A rounded root alone can give either branch of the sign law.
pub(super) fn update_max(best: &mut CrackReport, r: CrackReport) {
    best.crack_long = best.crack_long.max(r.crack_long);
    best.crack_short = best.crack_short.max(r.crack_short);
    best.crack_ratio = best.crack_ratio.max(r.crack_ratio);
    if r.criterion() > best.criterion() {
        best.critical = r.critical;
        best.governing_crack = r.governing_crack;
    }
    best.utilization = best.utilization.max(r.utilization);
    best.steel_utilization = best.steel_utilization.max(r.steel_utilization);
}
impl Shell {
    /// Research sizing including angular verification and bounded crack top-up.
    /// Keep the independently checked reference if redistribution costs more.
    pub(crate) fn design_rows_refined(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        study: RowStudy,
    ) -> Result<RowDesign, String> {
        let study = RowStudy {
            law: CrackLaw::FullTension,
            ..study
        };
        if study.strength_seed.is_some()
            && d.iter().all(|c| {
                [c.design, c.design_long]
                    .iter()
                    .all(|f| f.n == [0.; 3] && f.m == [0.; 3])
            })
        {
            let result = self.start_rows(d, limits, background, study, |mut search, base| {
                let mut improved = false;
                let mut layout =
                    search.moving_topup(self, d, base, study.joint, &mut improved, true);
                let area = |q: &RowLayout| totals(q).iter().sum::<f64>();
                if layout
                    .as_ref()
                    .is_none_or(|r| !improved && area(&r.rows) > 1.25 * area(&r.strength))
                {
                    // Same element, loads and cache. Retry the original moving-peak
                    // search before resorting to the expensive alternative fit.
                    search.critical.clear();
                    search.last_error = None;
                    if let Some(full) = if layout.is_none() {
                        None
                    } else {
                        search.moving_topup(self, d, base, study.joint, &mut false, false)
                    } {
                        if layout
                            .as_ref()
                            .is_none_or(|r| area(&full.rows) < area(&r.rows))
                        {
                            layout = Some(full);
                            improved = false;
                        }
                    }
                }
                Ok(layout.map(|r| (r, improved)))
            })?;
            if let Some((r, improved)) = result {
                Self::require_strength_rows(&r.strength, &r.rows)?;
                let total = |rows: &RowLayout| totals(rows).iter().sum::<f64>();
                if !improved && total(&r.rows) > 1.25 * total(&r.strength) {
                    if let Ok(other) = self.refined_candidate(d, limits, background, study) {
                        Self::require_strength_rows(&other.strength, &other.rows)?;
                        if total(&other.rows) < total(&r.rows) {
                            return Ok(other);
                        }
                    }
                }
                return Ok(r);
            }
        }
        let result = match self.refined_candidate(d, limits, background, study) {
            Ok(r) => r,
            Err(err) if study.strength_seed.is_some() => {
                self.start_rows(d, limits, background, study, |mut s, base| {
                    s.moving_topup(self, d, base, study.joint, &mut false, false)
                        .ok_or(err)
                })?
            }
            Err(err) => return Err(err),
        };
        Self::require_strength_rows(&result.strength, &result.rows)?;
        Ok(result)
    }

    /// The same face, direction, row and cover must retain at least the ULS area.
    pub fn require_strength_rows(base: &RowLayout, rows: &RowLayout) -> Result<(), String> {
        for (i, (before, after)) in base.iter().zip(rows).enumerate() {
            for (j, bar) in before.iter().enumerate() {
                if !after.get(j).is_some_and(|r| {
                    r.cover_mm == bar.cover_mm
                        && r.area_cm2.is_finite()
                        && r.area_cm2 + 1e-9 >= bar.area_cm2
                }) {
                    return Err(format!(
                        "ULS group {} row {} lost area or moved",
                        i + 1,
                        j + 1
                    ));
                }
            }
        }
        Ok(())
    }

    fn refined_candidate(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        study: RowStudy,
    ) -> Result<RowDesign, String> {
        // A successful joint pass includes the very same initial candidate.
        // Refinement only commits fully checked, strictly cheaper proposals.
        if study.joint && study.strength_seed.is_some() {
            if let Ok(v) = self.design_rows_study(d, limits, background, study) {
                if v.verification.passed()
                    && v.verification
                        .cracks
                        .as_ref()
                        .is_ok_and(|c| c.criterion() <= 1. + 1e-9)
                {
                    return Ok(v);
                }
            }
        }
        let reference = self.design_rows_study(
            d,
            limits,
            background,
            RowStudy {
                joint: false,
                ..study
            },
        )?;
        let correct = |mut design: RowDesign| -> Result<RowDesign, String> {
            let base = totals(&design.strength);
            let max: [f64; 4] = std::array::from_fn(|i| limits[i].iter().map(|r| r.area_cm2).sum());
            for pass in 0..9 {
                let v = self.check_rows_with_law(d, &design.rows, study.law)?;
                if !v.within_area_limits || v.strength_failure.is_some() {
                    return Err("Нарушены ограничения по площади или прочности".into());
                }
                let ratio = v.cracks.as_ref().map_err(Clone::clone)?.criterion();
                if ratio <= 1. + 1e-9 {
                    design.verification = v;
                    return Ok(design);
                }
                let grow = 1. + (1.25 * (ratio - 1.) + 0.0001).max(0.0002 * (1u32 << pass) as f64);
                let all = pass > 2 || (0..4).all(|i| v.areas[i] <= base[i] + 1e-6);
                let q: Units = std::array::from_fn(|i| {
                    let area = if all || v.areas[i] > base[i] + 1e-6 {
                        (v.areas[i] * grow * 100.).ceil() / 100.
                    } else {
                        v.areas[i]
                    };
                    units(area.min(max[i]))
                });
                let mut rows =
                    allocate_capped(limits, q, self.settings.maximum_area(self.thickness_mm));
                apply_background(&mut rows, background);
                if totals(&rows) == v.areas {
                    break;
                }
                design.rows = rows;
            }
            Err("Не удалось подтвердить раскрытие после уточнения углов".into())
        };
        let plain = correct(reference);
        if !study.joint {
            return plain;
        }
        let other = self
            .design_rows_study(d, limits, background, study)
            .and_then(correct);
        match (plain, other) {
            (Ok(a), Ok(b)) => Ok(
                if totals(&b.rows).iter().sum::<f64>() < totals(&a.rows).iter().sum::<f64>() {
                    b
                } else {
                    a
                },
            ),
            (Ok(a), _) | (_, Ok(a)) => Ok(a),
            (Err(e), Err(_)) => Err(e),
        }
    }
}

#[cfg(test)]
mod phi3_fibres {
    use super::*;
    #[test]
    fn zero_fibre_is_not_in_tension() {
        for k in [-1. / 1024., 0., 1. / 1024.] {
            let mut s = ndm::State {
                e: f64::abs(k) * 128.,
                k,
                residual: 0.,
            };
            assert!(!full_tension(s, 256.));
            s.e += 1e-10;
            assert!(full_tension(s, 256.));
            s.e -= 2e-10;
            assert!(!full_tension(s, 256.));
        }
    }
}

// Costs in hundredths of cm²/m. This path is only for a frozen ULS layout
// and pure service loads. The whole envelope is checked after every proposal.
impl Search<'_> {
    fn moving_topup(
        &mut self,
        shell: &Shell,
        demands: &[Demand],
        base: Units,
        joint: bool,
        improved: &mut bool,
        allow_tracking: bool,
    ) -> Option<RowDesign> {
        let mut track = false;
        let mut current = base;
        for _ in 0..8 {
            let rows = self.layout(current);
            let subset: Vec<_> = if track {
                demands
                    .iter()
                    .copied()
                    .filter(|d| self.critical.iter().any(|&(i, _)| self.raw[i].id == d.id))
                    .collect()
            } else {
                vec![]
            };
            let mut v = shell
                .check_rows_with_law(
                    if subset.is_empty() { demands } else { &subset },
                    &rows,
                    self.law,
                )
                .ok()?;
            if !subset.is_empty() {
                if let Some(r) = self.working_report(base, &rows) {
                    v.cracks = Ok(r);
                } else {
                    v = shell.check_rows_with_law(demands, &rows, self.law).ok()?;
                }
            }
            if v.passed() {
                if current != base && joint {
                    if track {
                        let saved = self.critical.clone();
                        let candidate = self.refine_inner(shell, demands, base, current, v, true);
                        let check = shell
                            .check_rows_with_law(demands, &candidate.rows, self.law)
                            .ok()?;
                        if check.passed()
                            && (totals(&candidate.rows) != totals(&rows)
                                || totals(&rows).iter().sum::<f64>()
                                    <= 1.25 * totals(&self.layout(base)).iter().sum::<f64>())
                        {
                            *improved = totals(&candidate.rows).iter().sum::<f64>() + 1e-8
                                < totals(&rows).iter().sum::<f64>();
                            return Some(RowDesign {
                                verification: check,
                                ..candidate
                            });
                        }
                        self.critical = saved;
                        let start = shell.check_rows_with_law(demands, &rows, self.law).ok()?;
                        if start.passed() {
                            return Some(self.refine(shell, demands, base, current, start));
                        }
                        if let Some(k) = start.cracks.ok()?.critical {
                            if !self.add_cut(k) {
                                return None;
                            }
                            current = self.supplement(current, k.angle_rad)?;
                            continue;
                        }
                        return None;
                    }
                    return Some(self.refine(shell, demands, base, current, v));
                }
                return Some(RowDesign {
                    strength: self.layout(base),
                    rows,
                    verification: v,
                });
            }
            let report = v.cracks.as_ref().ok()?;
            let dir = report.critical.as_ref()?;
            let ci = self.raw.iter().position(|c| c.id == dir.combination)?;
            let key = (ci, dir.angle_rad);
            if self.critical.contains(&key) {
                return None;
            }
            self.critical.push(key);
            let tentative = self.supplement(current, dir.angle_rad)?;
            // Cheap fixed-angle proposal is often sufficient. A moving maximum
            // must instead be followed on its own combination, not at a fixed angle.
            let value = |q| -> Option<f64> {
                let layout = self.layout(q);
                angular::scan_case(self.group, &self.raw[ci], &layout, self.law)
                    .ok()
                    .map(|r| r.criterion())
            };
            let at_trial = value(tentative)?;
            if fixed_improves(report.criterion(), at_trial) {
                if allow_tracking && joint && at_trial > 1.10 {
                    track = true;
                }
                current = tentative;
                continue;
            }
            track = allow_tracking && joint;
            let value = |q| -> Option<f64> {
                if track {
                    let rows = self.layout(q);
                    if let Some(u) =
                        angular::around(self.group, &self.raw[ci], &rows, self.law, dir.angle_rad)
                    {
                        if u > 1.005 && u < report.criterion() {
                            return Some(u);
                        }
                    }
                }
                value(q)
            };
            let start = report.criterion();
            let mut candidates = Vec::new();
            for j in 0..4 {
                let cap = self.capacity(j).saturating_sub(current[j]);
                if cap == 0 {
                    continue;
                }
                let step = 100.min(cap);
                let mut probe = current;
                probe[j] += step;
                if let Some(u) = value(probe) {
                    let gain = (start - u) / step as f64;
                    if gain > 1e-12 {
                        candidates.push((gain, j, step, u, cap));
                    }
                }
            }
            candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
            let mut best = None;
            let mut budget = u32::MAX;
            for (gain, j, step, u, cap) in candidates {
                if budget == 1 {
                    break;
                }
                let estimate = (start - 1.) / gain;
                if best.is_some() && estimate > 1.3 * budget as f64 {
                    continue;
                }
                let top = cap.min(budget - 1);
                let make = |d| {
                    let mut q = current;
                    q[j] += d;
                    q
                };
                let mut hi = step.min(top);
                let mut high = if hi == step { u } else { value(make(hi))? };
                let mut lo = 0;
                let mut low = start;
                // Secant prediction with bounded growth. Keep the last failing
                // point and a verified upper bound. Never accept extrapolation.
                while high > 1. + 1e-9 && hi < top {
                    let delta = if low > high {
                        ((high - 1.) * (hi - lo) as f64 / (low - high)).ceil() as u32
                    } else {
                        hi
                    };
                    lo = hi;
                    low = high;
                    hi = hi.saturating_add(delta.clamp(1, hi * 4)).min(top);
                    if let Some(x) = value(make(hi)) {
                        high = x;
                    } else {
                        break;
                    }
                    if high >= low && high > 1. + 1e-9 {
                        break;
                    }
                }
                if high > 1. + 1e-9 {
                    continue;
                }
                while hi > lo + 1 {
                    let t = ((low - 1.) / (low - high)).clamp(0., 1.);
                    let mid = (lo + ((hi - lo) as f64 * t).round() as u32).clamp(lo + 1, hi - 1);
                    match value(make(mid)) {
                        Some(x) if x <= 1. + 1e-9 => {
                            hi = mid;
                            high = x;
                        }
                        Some(x) => {
                            lo = mid;
                            low = x;
                        }
                        None => break,
                    }
                }
                budget = hi;
                best = Some(make(hi));
            }
            current = best?;
        }
        None
    }
}

// Keep a productive multi-row step. Re-rank only if more than 80% of
// the original excess remains after following the peak on the same case.
fn fixed_improves(start: f64, trial: f64) -> bool {
    trial <= 1. + 1e-9 || trial - 1. <= 0.8 * (start - 1.)
}
#[test]
fn distinguish_drifting_peak_from_productive_joint_step() {
    assert!(!fixed_improves(1.07787, 1.07743));
    assert!(fixed_improves(1.238, 1.00132));
    assert!(fixed_improves(1.00001, 1.));
}

// Only pure service cases with fixed strength rows. A failed scan is a
// counterexample. A successful scan is never sufficient for acceptance.
impl Search<'_> {
    pub(super) fn reject_active(&self, rows: &RowLayout, base: Units) -> Option<Direction> {
        if self.critical.is_empty() {
            return None;
        }
        self.violation(base, rows)
    }

    // Reduced fit with separation. Include the latest violating case first.
    // Retry from the same origin when the full check supplies another case.
    pub(super) fn focused_fit(
        &mut self,
        shell: &Shell,
        d: &[Demand],
        base: Units,
        hint: Units,
    ) -> Option<Units> {
        if !self.critical.is_empty() {
            let saved = self.critical.clone();
            let found = self.fit_with_cuts(shell, d, base, hint);
            self.critical = saved;
            if found.is_some() {
                return found;
            }
        }
        let mut active = Vec::new();
        for &(ci, _) in self.critical.iter().rev() {
            if !active.contains(&ci) {
                active.push(ci);
            }
        }
        if active.is_empty() {
            return None;
        }
        let saved = std::mem::take(&mut self.critical);
        let mut result = None;
        for _ in 0..4 {
            self.active_fit = active.clone();
            let Ok(q) = self.fit(base, true, Some(hint)) else {
                break;
            };
            let Ok(v) = shell.check_rows_with_law(d, &self.layout(q), self.law) else {
                break;
            };
            if v.passed() {
                result = Some(q);
                break;
            }
            let Some(id) = v
                .cracks
                .ok()
                .and_then(|r| r.critical)
                .map(|k| k.combination)
            else {
                break;
            };
            let Some(ci) = self.raw.iter().position(|c| c.id == id) else {
                break;
            };
            if active.contains(&ci) {
                break;
            }
            active.insert(0, ci);
        }
        self.active_fit.clear();
        self.critical = saved;
        result
    }
}

// Provisional report for sizing only. Full angular recheck is mandatory
// before returning a layout, including when a previously quiet case governs.
impl Search<'_> {
    fn working_report(&self, base: Units, rows: &RowLayout) -> Option<CrackReport> {
        let mut worst = CrackReport::default();
        let seed = self.layout(base);
        let mut extra = None;
        for (i, c) in self.raw.iter().enumerate() {
            if self.critical.iter().any(|&(j, _)| i == j) {
                update_max(
                    &mut worst,
                    angular::scan_case(self.group, c, rows, self.law).ok()?,
                );
            } else {
                let initial = angular::scan_case(self.group, c, &seed, self.law).ok()?;
                if let Some(dir) = initial.critical {
                    let r = service(
                        self.group,
                        std::slice::from_ref(c),
                        rows,
                        &[dir.angle_rad],
                        false,
                        self.law,
                    )
                    .ok()?;
                    if r.criterion() > 1. && r.criterion() > extra.map_or(0., |(_, u)| u) {
                        extra = Some((i, r.criterion()));
                    }
                }
            }
        }
        if let Some((i, _)) = extra {
            update_max(
                &mut worst,
                angular::scan_case(self.group, &self.raw[i], rows, self.law).ok()?,
            );
        }
        Some(worst)
    }
}

impl Search<'_> {
    fn violation(&self, base: Units, rows: &RowLayout) -> Option<Direction> {
        let seed = self.layout(base);
        let mut anchors: Vec<(usize, f64, f64)> = Vec::new();
        for &(ci, a) in self.critical.iter().rev() {
            if !anchors.iter().any(|&(i, _, _)| i == ci) {
                anchors.push((ci, a, f64::INFINITY));
            }
        }
        for (i, c) in self.raw.iter().enumerate() {
            let r = angular::scan_case(self.group, c, &seed, self.law).ok()?;
            if r.criterion() < 1. {
                continue;
            }
            let Some(k) = r.critical else {
                continue;
            };
            if let Some(prev) = anchors
                .iter_mut()
                .find(|(_, a, _)| (k.angle_rad - *a).sin().abs() < 0.20)
            {
                if r.criterion() > prev.2 {
                    *prev = (i, k.angle_rad, r.criterion());
                }
            } else {
                anchors.push((i, k.angle_rad, r.criterion()));
            }
        }
        // The second peak can emerge well away from every initial maximum.
        // Probe the remaining directions across all combinations and follow
        // the most highly loaded one even if its own first peak is elsewhere.
        let angles: Vec<_> = (0..180)
            .step_by(15)
            .map(|a| (a as f64).to_radians())
            .filter(|&a| anchors.iter().all(|&(_, b, _)| (a - b).sin().abs() > 0.34))
            .collect();
        if !angles.is_empty() {
            let other = service(self.group, self.raw, rows, &angles, false, self.law).ok()?;
            if other.criterion() > 0.85 {
                if let Some(k) = other.critical {
                    let ci = self.raw.iter().position(|c| c.id == k.combination)?;
                    anchors.push((ci, k.angle_rad, other.criterion()));
                }
            }
        }
        let mut worst = CrackReport::default();
        for (i, a, _) in anchors {
            let r = angular::local_report(self.group, &self.raw[i], rows, self.law, a)?;
            update_max(&mut worst, r);
        }
        if worst.criterion() > 1. + 1e-8 {
            worst.critical
        } else {
            None
        }
    }

    fn fit_with_cuts(
        &mut self,
        shell: &Shell,
        d: &[Demand],
        base: Units,
        hint: Units,
    ) -> Option<Units> {
        for _ in 0..3 {
            for &(i, _) in self.critical.iter().rev() {
                if !self.active_fit.contains(&i) {
                    self.active_fit.push(i);
                }
            }
            let attempt = self.fit(base, true, Some(hint));
            self.active_fit.clear();
            let q = attempt.ok()?;
            let rows = self.layout(q);
            if let Some(k) = self.violation(base, &rows) {
                if !self.add_cut(k) {
                    return None;
                }
                continue;
            }
            let v = shell.check_rows_with_law(d, &rows, self.law).ok()?;
            if v.passed() {
                return Some(q);
            }
            if !self.add_cut(v.cracks.ok()?.critical?) {
                return None;
            }
        }
        None
    }
}
