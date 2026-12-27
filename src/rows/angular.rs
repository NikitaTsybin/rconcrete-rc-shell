//! Per-combination angular envelopes and per-design caches.
use super::*;
mod gradient;
impl Shell {
    /// Независимый от поиска угла обход по обеим ширинам.
    pub fn dense_widths(&self, d: &[Demand], r: &RowLayout) -> Result<[f64; 3], String> {
        let (g, raw) = prepare(self, r, d)?;
        let (cases, _) = actions(&g, &raw, r)?;
        let angles: Vec<_> = (0..1800).map(|j| (j as f64 / 10.).to_radians()).collect();
        let mut v = service(&g, &cases, r, &angles, false, CrackLaw::FullTension)?;
        study::update_max(
            &mut v,
            confirm_widths(&g, &cases, r, CrackLaw::FullTension, false)?,
        );
        Ok([v.crack_long, v.crack_short, v.criterion()])
    }
}
pub(super) struct Trace {
    pub path: CrackPath,
    pub lambda: f64,
    pub pre: ndm::State,
    pub crc: ndm::State,
    pub state: ndm::State,
}
use std::f64::consts::PI;

pub(super) fn envelope(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
    _original: &[f64],
    early: bool,
    law: CrackLaw,
) -> Result<CrackReport, String> {
    if early {
        return early_trial(g, cases, rows, law);
    }
    let mut result = CrackReport::default();
    for c in cases {
        let report = scan_case(g, c, rows, law).map_err(|(_, message)| message)?;
        study::update_max(&mut result, report);
        if early && result.criterion() > 1. + 1e-8 {
            break;
        }
    }
    Ok(result)
}

// One equilibrium evaluation supplies both width envelopes. The state bits
// distinguish full/long cracking and full/long tension independently.
#[derive(Clone, Copy)]
struct Point {
    gap: [f64; 2],
    angle: f64,
    // Длительная ширина, кратковременная ширина, деформация стали.
    width: [f64; 3],
    state: u8,
}

struct Scan<'a> {
    g: &'a Group,
    case: &'a Combined,
    rows: &'a RowLayout,
    law: CrackLaw,
    best: CrackReport,
    memo: HashMap<u64, Point>,
}

type Failure = (f64, String);

impl Scan<'_> {
    fn at(&mut self, angle: f64) -> Result<Point, Failure> {
        let a = angle.rem_euclid(PI);
        if let Some(v) = self.memo.get(&a.to_bits()) {
            return Ok(Point { angle, ..*v });
        }
        let mut state = 0;
        let mut gap = [-1.; 2];
        let r = service_scan(
            self.g,
            std::slice::from_ref(self.case),
            self.rows,
            &[a],
            false,
            self.law,
            |_, _, bits, v| {
                state = bits;
                gap = v
            },
        )
        .map_err(|message| (a, message))?;
        let width = [
            r.crack_long / self.g.settings.acrcl,
            r.crack_short / self.g.settings.acrcsh,
            r.steel_utilization,
        ];
        study::update_max(&mut self.best, r);
        self.memo.insert(
            a.to_bits(),
            Point {
                gap,
                angle,
                width,
                state,
            },
        );
        Ok(Point {
            gap,
            angle,
            width,
            state,
        })
    }

    fn transition(&mut self, mut a: Point, mut b: Point, flag: u8) -> Result<(), Failure> {
        // The two endpoint reports are already in best. Each bisection
        // samples the new endpoint on one side of the discontinuity.
        for _ in 0..24 {
            if b.angle - a.angle < 1e-8 {
                break;
            }
            let m = self.at(0.5 * (a.angle + b.angle))?;
            if (m.state ^ a.state) & flag == 0 {
                a = m;
            } else {
                b = m;
            }
        }
        Ok(())
    }
}

fn compute_case(
    g: &Group,
    case: &Combined,
    rows: &RowLayout,
    law: CrackLaw,
    confirm: bool,
    reject_only: bool,
) -> Result<CrackReport, Failure> {
    let mut scan = Scan {
        g,
        case,
        rows,
        law,
        best: CrackReport::default(),
        memo: HashMap::new(),
    };
    scan.refined_widths(confirm, reject_only)?;
    if confirm && !(reject_only && scan.best.criterion() > 1. + 1e-8) {
        for a in [case.norm[0], case.long[0]]
            .into_iter()
            .flat_map(Forces::principal_angles)
        {
            scan.at(a)?;
        }
    }
    Ok(scan.best)
}

// Keep the full grid out of the optimizer's trial cache. A pair of
// uncracked samples can straddle a narrow cracked interval.
pub(super) fn confirm_widths(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
    law: CrackLaw,
    reject_only: bool,
) -> Result<CrackReport, String> {
    let mut best = CrackReport::default();
    for c in cases {
        let report = compute_case(g, c, rows, law, true, reject_only)
            .map_err(|(a, msg)| format!("{} · {} · {:.4}°", msg, c.id, a.to_degrees()))?;
        study::update_max(&mut best, report);
        if reject_only && best.criterion() > 1. + 1e-8 {
            break;
        }
    }
    Ok(best)
}
// An explicit per-element scope. Settings and material are fixed by the
// caller. Include the actual loads after wall action updates and row geometry.
use std::cell::RefCell;
use std::collections::HashMap;
#[derive(Default)]
struct Memo {
    long_rows: Option<RowLayout>,
    long_key: (u64, usize),
    long_values: HashMap<[u64; 3], RowWidths>,
    cases: HashMap<Vec<u64>, Result<CrackReport, Failure>>,
    stats: [u64; 6],
    last: Option<(u64, f64)>,
}
thread_local! {static MEMO:RefCell<Option<Memo>>=const{RefCell::new(None)};}
pub(crate) fn with_crack_cache<T>(f: impl FnOnce() -> T) -> (T, [u64; 6]) {
    struct Close(Option<Memo>);
    impl Drop for Close {
        fn drop(&mut self) {
            MEMO.with(|m| m.replace(self.0.take()));
        }
    }
    let _close = Close(MEMO.with(|m| m.replace(Some(Memo::default()))));
    let v = f();
    (v, MEMO.with(|m| m.borrow().as_ref().unwrap().stats))
}
fn key(c: &Combined, rows: &RowLayout, law: CrackLaw) -> Vec<u64> {
    let mut k = Vec::with_capacity(46);
    k.extend([law as u64, c.id]);
    for f in [c.norm[0], c.long[0]] {
        k.extend(f.n.map(f64::to_bits));
        k.extend(f.m.map(f64::to_bits));
    }
    for l in rows {
        k.push(l.len() as u64);
        for b in l {
            k.extend([
                b.area_cm2.to_bits(),
                b.cover_mm.to_bits(),
                b.diameter_mm.unwrap_or(0.).to_bits(),
            ]);
        }
    }
    k
}
pub(super) fn scan_case(
    g: &Group,
    c: &Combined,
    rows: &RowLayout,
    law: CrackLaw,
) -> Result<CrackReport, Failure> {
    let k = key(c, rows, law);
    if let Some(r) = MEMO.with(|m| {
        let mut b = m.borrow_mut();
        let t = b.as_mut()?;
        t.stats[0] += 1;
        let r = t.cases.get(&k)?.clone();
        t.stats[1] += 1;
        Some(r)
    }) {
        return r;
    }
    let r = compute_case(g, c, rows, law, false, false);
    MEMO.with(|m| {
        if let Some(t) = m.borrow_mut().as_mut() {
            if t.cases.len() >= 16000 {
                t.cases.clear();
            }
            t.cases.insert(k, r.clone());
        }
    });
    r
}
// Only for Boolean trials. Test the governing combination first. A failed
// coarse grid point is sufficient for rejection, never for acceptance.
fn early_trial(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
    law: CrackLaw,
) -> Result<CrackReport, String> {
    let last = MEMO.with(|m| {
        let mut b = m.borrow_mut();
        let t = b.as_mut()?;
        t.stats[2] += 1;
        t.last
    });
    let prior = last.and_then(|(id, _)| cases.iter().position(|v| v.id == id));
    let mut best = CrackReport::default();
    if let (Some(i), Some((_, a))) = (prior, last) {
        let angle = a;
        let sample = service(g, &cases[i..=i], rows, &[angle], true, law)?;
        if sample.criterion() > 1. + 1e-8 {
            MEMO.with(|m| m.borrow_mut().as_mut().unwrap().stats[3] += 1);
            return Ok(sample);
        }
    }
    for i in prior
        .into_iter()
        .chain((0..cases.len()).filter(|i| Some(*i) != prior))
    {
        let r = scan_case(g, &cases[i], rows, law).map_err(|(_, msg)| msg)?;
        if r.criterion() > 1. + 1e-8 {
            if let Some(d) = r.critical {
                MEMO.with(|m| {
                    if let Some(t) = m.borrow_mut().as_mut() {
                        t.last = Some((d.combination, d.angle_rad))
                    }
                });
            }
            return Ok(r);
        }
        study::update_max(&mut best, r);
    }
    Ok(best)
}

// Per-action scan. Keep both width envelopes. No maxima are transferred
// between load pairs. Angles are periodic modulo 180 degrees.
fn local_peak(l: f64, v: f64, r: f64) -> bool {
    v > 0. && v >= l && v >= r && (v > l || v > r)
}
fn width_peaks<E>(mut eval: impl FnMut(usize) -> Result<Point, E>) -> Result<Vec<Point>, E> {
    let mut coarse = Vec::with_capacity(60);
    // Seed at 15 degrees. Probe the intervening 3 degree grid even when
    // both endpoints agree: a secondary peak can be invisible at 15°.
    for j in (0..180).step_by(15) {
        coarse.push(eval(j)?);
    }
    let mut points = Vec::with_capacity(90);
    for (j, &point) in coarse.iter().enumerate() {
        points.push(point);
        for offset in [3, 6, 9, 12] {
            points.push(eval(15 * j + offset)?);
        }
    }
    let mut out = Vec::with_capacity(108);
    for j in 0..60 {
        let l = points[(j + 59) % 60];
        let a = points[j];
        let b = points[(j + 1) % 60];
        let r = points[(j + 2) % 60];
        out.push(a);
        if a.state != b.state
            || (0..3).any(|k| {
                local_peak(l.width[k], a.width[k], b.width[k])
                    || local_peak(a.width[k], b.width[k], r.width[k])
                    || a.width[k].max(b.width[k]) >= 0.89
            })
        {
            out.push(eval(3 * j + 1)?);
            out.push(eval(3 * j + 2)?);
        }
    }
    Ok(out)
}

impl Scan<'_> {
    // Локальный максимум деформации может находиться между двумя
    // нетрещиноватыми направлениями. Ищем его отдельно для S и SL.
    fn hidden_cracks(&mut self, points: &[Point]) -> Result<(), Failure> {
        let n = points.len();
        for j in 0..n {
            let mut l = points[(j + n - 1) % n];
            let m = points[j];
            let mut r = points[(j + 1) % n];
            if j == 0 {
                l.angle -= PI
            }
            if j + 1 == n {
                r.angle += PI
            }
            for (i, f) in [self.case.norm[0], self.case.long[0]]
                .into_iter()
                .enumerate()
            {
                if i == 1 && f.n == self.case.norm[0].n && f.m == self.case.norm[0].m {
                    continue;
                }
                let (x, y, z) = (l.gap[i], m.gap[i], r.gap[i]);
                if !(-0.00002..0.).contains(&y) || y < x || y < z || (y == x && y == z) {
                    continue;
                }
                let (mut lo, mut hi) = (l.angle, r.angle);
                let mut slope = gradient::onset_slope(self, f, lo)
                    .zip(gradient::onset_slope(self, f, hi))
                    .filter(|(a, b)| *a > 0. && *b < 0.);
                // При изломе ветви используем параболу по трём имеющимся значениям.
                let a = m.angle - l.angle;
                let b = r.angle - m.angle;
                let offset =
                    (b * b * (y - x) - a * a * (y - z)) / (2. * (b * (y - x) + a * (y - z)));
                let mut theta = (m.angle + offset).clamp(lo, hi);
                for _ in 0..9 {
                    let p = self.at(theta)?;
                    let bit = 4 << i;
                    if p.state & bit != 0 {
                        self.transition(l, p, bit)?;
                        self.transition(p, r, bit)?;
                        for k in 0..2 {
                            if p.width[k] > 0. {
                                self.zoom(l, p, r, k)?;
                            }
                        }
                        break;
                    }
                    let Some((dl, dr)) = slope else { break };
                    let Some(d) = gradient::onset_slope(self, f, theta) else {
                        break;
                    };
                    if d.abs() < 1e-12 {
                        break;
                    }
                    if d > 0. {
                        lo = theta;
                        slope = Some((d, dr))
                    } else {
                        hi = theta;
                        slope = Some((dl, d))
                    }
                    let (u, v) = slope.unwrap();
                    let next = lo + (hi - lo) * u / (u - v);
                    if (next - theta).abs() < 1e-9 {
                        break;
                    }
                    theta = next;
                }
            }
        }
        Ok(())
    }
    fn refined_widths(&mut self, confirm: bool, reject_only: bool) -> Result<(), Failure> {
        let points = if confirm {
            let mut out = Vec::with_capacity(180);
            for j in 0..180 {
                out.push(self.at((j as f64).to_radians())?);
                if reject_only && self.best.criterion() > 1. + 1e-8 {
                    return Ok(());
                }
            }
            out
        } else {
            width_peaks(|j| self.at((j as f64).to_radians()))?
        };
        self.hidden_cracks(&points)?;
        let n = points.len();
        let top = [
            self.best.crack_long / self.g.settings.acrcl,
            self.best.crack_short / self.g.settings.acrcsh,
            self.best.steel_utilization,
        ];
        // Inspect both sides of a change in crack state or full tension.
        // In particular, the kink at epsilon_min=0 may sit just inside
        // a sector whose largest sampled width is at the other endpoint.
        for i in 0..n {
            let m = points[i];
            let mut r = points[(i + 1) % n];
            if i + 1 == n {
                r.angle += PI;
            }
            let diff = m.state ^ r.state;
            if diff == 0 {
                continue;
            }
            // При переходе между осевым трещинообразованием и изгибом
            // равновесие при Ncrc может исчезнуть ещё до максимума ширины.
            for flag in [16, 32] {
                if diff & flag != 0 {
                    self.transition(m, r, flag)?;
                }
            }
            if !(0..2).any(|k| {
                m.width[k].max(r.width[k]) > 0.
                    && m.width[k].max(r.width[k]) >= 0.70 * top[k].min(1.)
            }) {
                continue;
            }
            for bit in [1, 2, 4, 8] {
                if diff & bit != 0 {
                    self.transition(m, r, bit)?;
                }
            }
        }
        // Refine all competing local peaks, not just the largest 15° seed.
        for i in 0..n {
            let mut l = points[(i + n - 1) % n];
            let m = points[i];
            let mut r = points[(i + 1) % n];
            if i == 0 {
                l.angle -= PI;
            }
            if i + 1 == n {
                r.angle += PI;
            }
            for (k, &bound) in top.iter().enumerate() {
                if k == 2 && m.width[k] < 0.8 {
                    continue;
                }
                if local_peak(l.width[k], m.width[k], r.width[k])
                    && m.width[k] >= 0.80 * bound.min(1.)
                {
                    self.zoom(l, m, r, k)?;
                }
            }
        }
        Ok(())
    }
    fn zoom(&mut self, mut l: Point, mut m: Point, mut r: Point, k: usize) -> Result<(), Failure> {
        if k < 2 && gradient::stationary(self, l, m, r, k)? {
            return Ok(());
        }
        // Retain every evaluation in the envelope, including wrap-around.
        let tol = if m.width[k] > 0.90 {
            1.0e-6_f64
        } else {
            0.005_f64
        }
        .to_radians();
        while (m.angle - l.angle).max(r.angle - m.angle) > tol {
            let a = self.at((l.angle + m.angle) * 0.5)?;
            let b = self.at((r.angle + m.angle) * 0.5)?;
            if a.width[k] > m.width[k] && a.width[k] >= b.width[k] {
                r = m;
                m = a;
            } else if b.width[k] > m.width[k] {
                l = m;
                m = b;
            } else {
                l = a;
                r = b;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod refine_tests {
    use super::*;
    #[test]
    fn secondary_peak_and_wrap_have_independent_brackets() {
        let mut seen = [false; 180];
        let _ = width_peaks(|i| {
            assert!(!seen[i]);
            seen[i] = true;
            let hill = |p: usize, h: f64| {
                let d = p.abs_diff(i);
                (h - 0.09 * d.min(180 - d) as f64).max(0.)
            };
            Ok::<_, ()>(Point {
                gap: [-1.; 2],
                angle: (i as f64).to_radians(),
                width: [hill(46, 0.96).max(hill(62, 1.02)), hill(179, 0.93), 0.],
                state: 0,
            })
        })
        .unwrap();
        assert!(seen[46] && seen[62] && seen[179]);
        assert!(seen.iter().filter(|&&b| b).count() < 180);
    }
    #[test]
    fn a_change_of_state_requires_interior_checks_on_both_sides() {
        let points = width_peaks(|i| {
            Ok::<_, ()>(Point {
                gap: [-1.; 2],
                angle: i as f64,
                width: [0.3, 0.2, 0.],
                state: u8::from(i >= 12),
            })
        })
        .unwrap();
        for a in [10., 11., 178., 179.] {
            assert!(points.iter().any(|p| p.angle == a));
        }
    }
}

// Predictor for line-search probes only. Never store this in the full scan cache.
pub(super) fn around(
    g: &Group,
    case: &Combined,
    rows: &RowLayout,
    law: CrackLaw,
    angle: f64,
) -> Option<f64> {
    let mut scan = Scan {
        g,
        case,
        rows,
        law,
        best: CrackReport::default(),
        memo: HashMap::new(),
    };
    let centre = angle.to_degrees().round();
    let mut p = Vec::new();
    for i in -5..=5 {
        p.push(scan.at((centre + i as f64).to_radians()).ok()?);
    }
    let mut strongest = 0;
    for i in 1..p.len() {
        if p[i].width[0].max(p[i].width[1]) > p[strongest].width[0].max(p[strongest].width[1]) {
            strongest = i;
        }
    }
    if strongest == 0 || strongest + 1 == p.len() {
        return None;
    }
    let mut m = p[strongest];
    let k = usize::from(m.width[1] > m.width[0]);
    if gradient::stationary(&mut scan, p[strongest - 1], m, p[strongest + 1], k).ok()? {
        return Some(scan.best.criterion());
    }
    let mut step = 1_f64.to_radians();
    for _ in 0..14 {
        step *= 0.5;
        let l = scan.at(m.angle - step).ok()?;
        let r = scan.at(m.angle + step).ok()?;
        for x in [l, r] {
            if x.width[0].max(x.width[1]) > m.width[0].max(m.width[1]) {
                m = x;
            }
        }
    }
    Some(scan.best.criterion())
}

// One layout at a time in the existing per-element cache. Key by the exact
// projected force pair and strip angle. Never cache failures or short width.
pub(super) fn long_width<F: FnOnce() -> Result<RowWidths, String>>(
    rows: &RowLayout,
    law: CrackLaw,
    angle: f64,
    force: [f64; 2],
    calc: F,
) -> Result<RowWidths, String> {
    MEMO.with(|cell| {
        let mut b = cell.borrow_mut();
        let Some(m) = b.as_mut() else {
            return calc();
        };
        let scope = (law as u64, 0usize);
        if m.long_key != scope || m.long_rows.as_ref() != Some(rows) {
            m.long_rows = Some(rows.clone());
            m.long_key = scope;
            m.long_values.clear();
        }
        let k = [angle.to_bits(), force[0].to_bits(), force[1].to_bits()];
        if let Some(v) = m.long_values.get(&k) {
            return Ok(v.clone());
        }
        let v = calc()?;
        if m.long_values.len() >= 8192 {
            m.long_values.clear();
        }
        m.long_values.insert(k, v.clone());
        Ok(v)
    })
}
#[test]
fn separate_long_widths_by_layout_angle_and_actions() {
    use std::cell::Cell;
    let count = Cell::new(0);
    let mut rows: RowLayout = std::array::from_fn(|_| {
        vec![BarRow {
            cover_mm: 40.,
            area_cm2: 12.,
            diameter_mm: None,
        }]
    });
    with_crack_cache(|| {
        let at = |q: &RowLayout, a, n| {
            long_width(q, CrackLaw::FullTension, a, [n, 2.], || {
                count.set(count.get() + 1);
                Ok((vec![count.get() as f64], 0., false, -1., false, 0.))
            })
            .unwrap()
            .0[0]
        };
        assert_eq!(at(&rows, 0., 1.), at(&rows, 0., 1.));
        assert_eq!(at(&rows, 0.1, 1.), 2.);
        assert_eq!(at(&rows, 0.1, 1. + f64::EPSILON), 3.);
        rows[0][0].area_cm2 += 0.01;
        assert_eq!(at(&rows, 0.1, 1.), 4.);
        rows[0][0].cover_mm += 1.;
        assert_eq!(at(&rows, 0.1, 1.), 5.);
    });
}

// Provisional angular search. Positive evidence can reject a candidate;
// the final check still covers every case and the whole half-circle.
pub(super) fn local_report(
    g: &Group,
    case: &Combined,
    rows: &RowLayout,
    law: CrackLaw,
    angle: f64,
) -> Option<CrackReport> {
    let mut scan = Scan {
        g,
        case,
        rows,
        law,
        best: CrackReport::default(),
        memo: HashMap::new(),
    };
    let centre = angle.to_degrees().round();
    let mut points = Vec::with_capacity(13);
    for j in -6..=6 {
        points.push(scan.at((centre + j as f64).to_radians()).ok()?);
    }
    for k in 0..3 {
        let i =
            (0..points.len()).max_by(|&a, &b| points[a].width[k].total_cmp(&points[b].width[k]))?;
        let peak = points[i].width[k];
        if peak < 0.92 {
            continue;
        }
        if i == 0 || i + 1 == points.len() {
            return scan_case(g, case, rows, law).ok();
        }
        let [l, m, r] = [points[i - 1], points[i], points[i + 1]];
        for (a, b) in [(l, m), (m, r)] {
            for bit in [1, 2, 4, 8] {
                if (a.state ^ b.state) & bit != 0 {
                    scan.transition(a, b, bit).ok()?;
                }
            }
        }
        scan.zoom(l, m, r, k).ok()?;
    }
    Some(scan.best)
}

#[test]
fn nested_memo_restores_outer_stats() {
    let (_, outer) = with_crack_cache(|| {
        MEMO.with(|m| m.borrow_mut().as_mut().unwrap().stats[0] = 17);
        let (_, inner) = with_crack_cache(|| {});
        assert_eq!(inner[0], 0);
    });
    assert_eq!(outer[0], 17);
    MEMO.with(|m| assert!(m.borrow().is_none()));
}
