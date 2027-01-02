use super::*;

#[derive(Clone, Debug)]
pub struct Crack {
    /// Доля нагрузки на участке, где образовалась трещина.
    pub lambda: f64,
    pub path: CrackPath,
    pub axial_only: bool,
    pub face: i8,
    pub angle_rad: f64,
    pub before: Solution,
    pub after: Solution,
}
#[derive(Clone, Debug, Default)]
pub struct Width {
    pub sigma: f64,
    pub sigma_crc: f64,
    pub equivalent_diameter: f64,
    pub tension_area: f64,
    pub spacing: f64,
    pub phi3: f64,
    pub psi: f64,
    pub width: f64,
}
#[derive(Clone, Debug)]
pub struct RowResult<R = Row> {
    pub row: R,
    pub full: Width,
    pub sustained: Width,
    pub long_mm: f64,
    pub short_mm: f64,
}
#[derive(Debug)]
pub struct Service<R = Row> {
    pub full: Solution,
    pub sustained: Solution,
    pub crack_full: Option<Crack>,
    pub crack_sustained: Option<Crack>,
    pub rows: Vec<RowResult<R>>,
    pub long_mm: f64,
    pub short_mm: f64,
    pub utilization: f64,
    pub overstress: bool,
}
impl<R> Service<R> {
    pub fn passed(&self) -> bool {
        !self.overstress && self.utilization <= 1. + 1e-8
    }
}

#[derive(Clone)]
struct Response {
    crack: Option<Crack>,
    applied: Solution,
    widths: Vec<Width>,
    overstress: bool,
}

// Один проход по РСУ на неизменном сечении. В S и SL отклик на
// одинаковые усилия один и тот же. Коэффициенты длительности применяются
// при сборке каждой пары. Изменение армирования создаёт новый проход.
pub(super) struct ServiceSweep<'a> {
    section: &'a Section,
    values: std::collections::HashMap<[u64; 6], Response>,
}

impl<'a> ServiceSweep<'a> {
    pub(super) fn new(section: &'a Section) -> Self {
        Self {
            section,
            values: Default::default(),
        }
    }

    fn response(&mut self, f: Load) -> Result<Response, String> {
        let key = load_key(f);
        if let Some(value) = self.values.get(&key) {
            return Ok(value.clone());
        }
        let value = self
            .section
            .service_response(f, oriented::Spacing::Parallel, None, None)?;
        if self.values.len() < 64 {
            self.values.insert(key, value.clone());
        }
        Ok(value)
    }

    pub(super) fn service(&mut self, full: Load, sustained: Load) -> Result<Service, String> {
        let a = self.response(full).map_err(|s| format!("S. {s}"))?;
        let b = self.response(sustained).map_err(|s| format!("SL. {s}"))?;
        Ok(self.section.combine(a, b, &self.section.rows))
    }
}

fn onset(q: State) -> Option<(f64, i8)> {
    limit::boundary(q.map(|v| v * (1. + 1e-9)), true)
}

// Local to one Envelope and one case. Full and sustained responses never mix.
// Only a previously valid cracked state is reusable. The onset and its load
// multiplier are solved again for the actual layout.
#[derive(Clone, Copy)]
pub(super) struct Seeds {
    before: State,
    lambda: f64,
    angle: f64,
    face: i8,
    axial_only: bool,
    after: State,
    applied: State,
}
impl Seeds {
    fn new(crack: &Option<Crack>, applied: &Solution) -> Option<Self> {
        Some(Self {
            before: crack.as_ref()?.before.q,
            lambda: crack.as_ref()?.lambda,
            angle: crack.as_ref()?.angle_rad,
            face: crack.as_ref()?.face,
            axial_only: crack.as_ref()?.axial_only,
            after: crack.as_ref()?.after.q,
            applied: applied.q,
        })
    }
}
pub(super) type Pair = [Option<Seeds>; 2];
impl<R> Service<R> {
    pub(super) fn seeds(&self) -> Pair {
        if self.overstress {
            return [None; 2];
        }
        [
            Seeds::new(&self.crack_full, &self.full),
            Seeds::new(&self.crack_sustained, &self.sustained),
        ]
    }
}
impl Section {
    // At fixed q the internal forces are affine in the physical row areas.
    // The new residual includes both the exact area increment (including
    // displaced concrete and row changes) and any change of the onset load.
    fn sls_seed(&self, target: Forces, q: State) -> (State, Option<Forces>) {
        if !pr::sls_analytic() {
            return (q, None);
        }
        pr::bump(pr::SlsPredict);
        let _time = pr::span(pr::SlsPredictNs);
        let f = self.response(q, self.material(Stage::Cracked));
        let residual = std::array::from_fn(|i| target[i] - f[i]);
        if let Some(d) = solver::linear(self.predictor_matrix(q, Stage::Cracked), residual) {
            if solver::norm(d) <= 0.5 * solver::norm(q).max(0.1) {
                pr::bump(pr::SlsPredicted);
                return (std::array::from_fn(|i| q[i] + d[i]), None);
            }
        }
        (q, Some(f))
    }

    // Уточняем одновременно шесть деформаций и множитель нагрузки.
    // На каждом шаге нормируем эпюру до первого достижения предела.
    fn ray(
        &self,
        offset: Forces,
        goal: Forces,
        initial: State,
        previous: Option<Seeds>,
    ) -> Option<(f64, Solution)> {
        pr::bump(pr::Onset);
        let _onset = pr::span(pr::OnsetNs);
        let m = self.material(Stage::Before);
        let mut q = previous.map_or(initial, |s| s.before);
        let mut k = previous.map_or(1., |s| s.lambda);
        let tol = 1e-9 + goal.iter().map(|x| x.abs()).fold(0., f64::max) * 1e-10;
        for iter in 0..if previous.is_some() { 6 } else { 12 } {
            pr::bump(pr::SlsRayStep);
            // The previous boundary belongs to the same material diagram.
            // Only reuse its normal for the first correction. Every new
            // state is projected again and checked at the current load.
            let (angle, face) = if let Some(seed) = previous.filter(|_| iter == 0) {
                (seed.angle, seed.face)
            } else {
                let peak = [-1., 1.]
                    .map(|s| {
                        let [x, y, g] = std::array::from_fn(|i| q[i] + s * q[i + 3]);
                        0.5 * (x + y + (x - y).hypot(g))
                    })
                    .into_iter()
                    .fold(0., f64::max);
                if peak < 1e-12 {
                    return None;
                }
                let (mut lo, mut hi) = (0.1 / peak, 0.15 / peak);
                let (mut angle, mut face) = onset(q.map(|v| v * hi))?;
                if limit::boundary(q.map(|v| v * hi * (1. - 1e-10)), true).is_some() {
                    for _ in 0..38 {
                        let mid = (lo + hi) * 0.5;
                        if let Some((a, s)) = limit::boundary(q.map(|v| v * mid), true) {
                            hi = mid;
                            angle = a;
                            face = s;
                        } else {
                            lo = mid;
                        }
                    }
                }
                q = q.map(|v| v * hi);
                k *= hi;
                (angle, face)
            };
            let f = self.response(q, m);
            let r: State = std::array::from_fn(|i| offset[i] + k * goal[i] - f[i]);
            let size = r.iter().map(|x| x.abs()).fold(0., f64::max);
            if !size.is_finite() || !k.is_finite() || k <= 0. {
                return None;
            }
            if size <= tol * k
                && k <= 1.
                && onset(q).is_some()
                && limit::boundary(q.map(|x| x * (1. - 1e-8)), true).is_none()
            {
                return Some((k, self.solution(q, size)));
            }
            let j = if iter == 0 && previous.is_some() && pr::sls_analytic() {
                self.predictor_matrix(q, Stage::Before)
            } else {
                self.tangent(q, m)
            };
            let u = solver::linear(j, r)?;
            let v = solver::linear(j, goal)?;
            let (s, c) = angle.sin_cos();
            let eps = |x: State, b: f64| -> f64 {
                let e = |i: usize| x[i] + b * face as f64 * x[i + 3];
                e(0) * c * c + e(1) * s * s + e(2) * s * c
            };
            let grad = |x: State| {
                if eps(q, -1.) > 0. {
                    (2. * eps(q, 1.) - 0.15) * eps(x, 1.) + 0.05 * eps(x, -1.)
                } else {
                    eps(x, 1.)
                }
            };
            let dk = -grad(u) / grad(v);
            if !dk.is_finite() {
                return None;
            }
            q = std::array::from_fn(|i| q[i] + u[i] + dk * v[i]);
            k += dk;
        }
        None
    }
    fn widths(&self, c: &Crack, applied: State, rule: oriented::Spacing) -> Vec<Width> {
        let m = self.material(Stage::Before);
        self.rows
            .iter()
            .enumerate()
            .map(|(i, row)| {
                let stress = |q| (200. * self.strain_at(i, q)).clamp(-m.rsc, m.rs);
                let sigma = stress(applied);
                let sigma_crc = stress(c.after.q);
                let mut out = Width {
                    sigma,
                    sigma_crc,
                    ..Width::default()
                };
                if sigma <= 0. {
                    return out;
                }
                let p = self.vector(i);
                let (area, perimeter) = {
                    let mut a = 0.;
                    let mut u = 0.;
                    for (j, other) in self.rows.iter().enumerate() {
                        if row.t.signum() != other.t.signum() || self.strain_at(j, applied) <= 0. {
                            continue;
                        }
                        let w = rule.weight(p, self.vector(j));
                        a += w * other.area;
                        u += w * other.area / other.diameter;
                    }
                    (a, u)
                };
                let d = crate::equivalent_diameter(area, perimeter);
                // Эпюра продольной деформации в направлении рассматриваемого ряда.
                let edges = |q: State| {
                    let component = |k: usize| p[0] * q[k] + p[1] * q[k + 1] + p[2] * q[k + 2];
                    let mid = component(0);
                    let bend = component(3).abs();
                    (mid + bend, mid - bend)
                };
                let (high, low) = edges(c.before.q);
                let xt = if high <= 0. {
                    0.
                } else if low >= 0. {
                    self.h
                } else {
                    self.h * high / (high - low)
                };
                let height = xt.max(2. * row.cover).min(0.5 * self.h);
                let spacing =
                    (5. * height * d / area).clamp((10. * d).max(100.), (40. * d).min(400.));
                let psi = (1. - 0.8 * sigma_crc.max(0.) / sigma).clamp(0.2, 1.);
                let (_, opp) = edges(applied);
                let phi3 = 1. + 0.2 * (1. + opp / (600. * m.rbt / m.eb)).clamp(0., 1.);
                out.equivalent_diameter = d;
                out.tension_area = area;
                out.spacing = spacing;
                out.psi = psi;
                out.phi3 = phi3;
                out.width = 0.5 * phi3 * psi * sigma / 200000. * spacing;
                out
            })
            .collect()
    }
    fn service_response(
        &self,
        f: Load,
        rule: oriented::Spacing,
        frame: Option<&oriented::OrientedSection>,
        seed: Option<Seeds>,
    ) -> Result<Response, String> {
        pr::bump(pr::Service);
        let _service = pr::span(pr::ServiceNs);
        let goal = self.target(f)?;

        let valid = |s: &Solution| {
            s.passed()
                && (0..self.rows.len()).all(|i| {
                    self.strain_at(i, s.q).abs() * 200.
                        <= self.material(Stage::Before).rs * (1. + 1e-7)
                })
        };
        let m = self.material(Stage::Before);
        let seed0 = solver::linear(self.tangent([0.; 6], m), goal).unwrap_or_default();
        let trial = self.newton(goal, m, seed0);
        // При подтверждённом равновесии ниже порога λ>1 не ищем.
        if let Some(s) = trial.as_ref().filter(|s| onset(s.q).is_none()) {
            if !valid(s) {
                return Err("ПС2: пределы сжатия или стали превышены до трещины".into());
            }
            return Ok(Response {
                applied: s.clone(),
                crack: None,
                widths: vec![Width::default(); self.rows.len()],
                overstress: false,
            });
        }
        let mut direction = goal;
        let mut offset = [0.; 6];
        let mut axial_only = false;
        let path = self.settings.crack_path;
        if path == CrackPath::FixedN && goal[..3].iter().any(|v| *v != 0.) {
            let axial = std::array::from_fn(|i| if i < 3 { goal[i] } else { 0. });
            if self
                .solve(axial, Stage::Before, None)
                .is_some_and(|s| onset(s.q).is_none() && valid(&s))
            {
                offset = axial;
                direction[..3].fill(0.);
            } else {
                direction = axial;
                axial_only = true;
            }
        }
        let at = |k: f64| std::array::from_fn(|i| offset[i] + k * direction[i]);
        let (mut lo, mut hi) = (0., 1.);
        let mut upper = if axial_only { None } else { trial };
        let previous = seed;
        let mut seed = None;
        // Недостижимый пробный уровень ограничивает поиск, но не подтверждает трещину.
        let continued = previous
            .filter(|s| s.axial_only == axial_only)
            .and_then(|s| {
                pr::bump(pr::SlsRayTry);
                let result = self.ray(offset, direction, seed0, Some(s))?;
                if !valid(&result.1) {
                    return None;
                }
                pr::bump(pr::SlsRayHit);
                Some(result)
            });
        if let Some((lambda, v)) = continued.or_else(|| self.ray(offset, direction, seed0, None)) {
            hi = lambda;
            lo = lambda;
            upper = Some(v);
        } else if upper.is_none() {
            upper = self.solve(at(1.), Stage::Before, None);
            if axial_only && upper.as_ref().is_some_and(|s| onset(s.q).is_none()) {
                return Err("ПС2: не подтверждено мембранное состояние".into());
            }
            if let Some(s) = upper.as_ref().filter(|s| onset(s.q).is_none() && valid(s)) {
                return Ok(Response {
                    applied: s.clone(),
                    crack: None,
                    widths: vec![Width::default(); self.rows.len()],
                    overstress: false,
                });
            }
        }
        for _ in 0..42 {
            if hi - lo < 1e-9 * hi && upper.is_some() {
                break;
            }
            let mid = (lo + hi) * 0.5;
            match self.solve(at(mid), Stage::Before, seed) {
                Some(s) if onset(s.q).is_none() => {
                    if !valid(&s) {
                        return Err("ПС2: до образования трещины достигнут другой предел".into());
                    }
                    lo = mid;
                    seed = Some(s.q);
                }
                Some(s) => {
                    hi = mid;
                    upper = Some(s);
                }
                None => {
                    hi = mid;
                    upper = None;
                }
            }
        }
        let before = upper.ok_or("ПС2: равновесие до образования трещины не подтверждено")?;
        let (angle_rad, face) = limit::governing(before.q.map(|v| v * (1. + 1e-9)), true)
            .ok_or("ПС2: нет подтверждённой границы")?;
        if !valid(&before) || hi - lo > 1e-7 * hi {
            return Err("ПС2: не удалось уточнить предел растяжения".into());
        }
        let cracked = |target, seed, at_onset: bool| {
            if let Some(old) = previous {
                pr::bump(pr::SlsWarmTry);
                let q = if at_onset { old.after } else { old.applied };
                let (q, initial) = self.sls_seed(target, q);
                if let Some(v) = self.sls_trial(target, q, initial).filter(|v| {
                    let ok = valid(v);
                    if !ok {
                        pr::bump(pr::SlsInvalid);
                    }
                    ok
                }) {
                    pr::bump(pr::SlsWarmHit);
                    pr::bump(if at_onset {
                        pr::SlsAfterHit
                    } else {
                        pr::SlsAppliedHit
                    });
                    return Some(v);
                }
                pr::bump(pr::SlsRetry);
            }
            self.solve(target, Stage::Cracked, Some(seed)).or_else(|| {
                let q = oriented::Frame::diagonal(frame?).cracked_seed(target)?;
                self.newton(target, self.material(Stage::Cracked), q)
            })
        };
        let after = cracked(at(hi), before.q, true)
            .ok_or("ПС2: нет равновесия без растяжения бетона при λP")?;
        let applied = cracked(goal, after.q, false)
            .ok_or("ПС2: нет равновесия без растяжения бетона при P")?;
        let overstress = !valid(&after) || !valid(&applied);
        let c = Crack {
            lambda: hi,
            path,
            axial_only,
            angle_rad,
            face,
            before,
            after,
        };
        Ok(Response {
            widths: self.widths(&c, applied.q, rule),
            crack: Some(c),
            applied,
            overstress,
        })
    }
    pub fn service(&self, full: Load, sustained: Load) -> Result<Service, String> {
        self.service_for(
            full,
            sustained,
            oriented::Spacing::Parallel,
            &self.rows,
            None,
        )
    }
    pub(super) fn service_for<R: Copy>(
        &self,
        full: Load,
        sustained: Load,
        rule: oriented::Spacing,
        labels: &[R],
        frame: Option<&oriented::OrientedSection>,
    ) -> Result<Service<R>, String> {
        self.service_from(full, sustained, rule, labels, frame, [None; 2])
    }
    pub(super) fn service_from<R: Copy>(
        &self,
        full: Load,
        sustained: Load,
        rule: oriented::Spacing,
        labels: &[R],
        frame: Option<&oriented::OrientedSection>,
        previous: Pair,
    ) -> Result<Service<R>, String> {
        let a = self
            .service_response(full, rule, frame, previous[0])
            .map_err(|s| format!("S. {s}"))?;
        let b = self
            .service_response(sustained, rule, frame, previous[1])
            .map_err(|s| format!("SL. {s}"))?;
        Ok(self.combine(a, b, labels))
    }

    fn combine<R: Copy>(&self, a: Response, b: Response, labels: &[R]) -> Service<R> {
        debug_assert_eq!(labels.len(), self.rows.len());
        let mut long_mm = 0_f64;
        let mut short_mm = 0_f64;
        let rows = labels
            .iter()
            .copied()
            .zip(a.widths.into_iter().zip(b.widths))
            .map(|(row, (full, sustained))| {
                let long = 1.4 * sustained.width;
                let short = long + full.width - sustained.width;
                long_mm = long_mm.max(long);
                short_mm = short_mm.max(short);
                RowResult {
                    row,
                    full,
                    sustained,
                    long_mm: long,
                    short_mm: short,
                }
            })
            .collect();
        Service {
            full: a.applied,
            sustained: b.applied,
            crack_full: a.crack,
            crack_sustained: b.crack,
            rows,
            long_mm,
            short_mm,
            utilization: (long_mm / self.settings.acrcl).max(short_mm / self.settings.acrcsh),
            overstress: a.overstress || b.overstress,
        }
    }
}

use crate::layered::profile as pr;
