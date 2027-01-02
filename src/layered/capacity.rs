//! Диагностика ПС1 после отказа при заданной нагрузке.
use super::{limit, Forces, Load, Section, Solution, Stage, State};

/// Координаты отсчитываются от срединной поверхности. Угол в радианах от +X.
#[derive(Clone, Copy, Debug)]
pub enum Governing {
    Concrete {
        face: i8,
        angle_rad: f64,
    },
    /// Группа X−, X+, Y−, Y+ и номер ряда в ней. Индексы от нуля.
    Steel {
        group: usize,
        index: usize,
    },
}

/// Состояние при исходной нагрузке или подтверждённый предел ниже неё.
/// Не подменяем решение при P деформациями при λP.
#[derive(Debug)]
pub enum StrengthReport {
    Equilibrium(Solution),
    Exhausted(RayLimit),
}

/// Обе границы получены при найденном равновесии. Нижняя допустима,
/// верхняя нарушает по меньшей мере один критерий ПС1.
#[derive(Debug)]
pub struct RayLimit {
    pub lambda: f64,
    pub admissible: Solution,
    pub upper_lambda: f64,
    pub exceeded: Solution,
    pub governing: Governing,
}

impl RayLimit {
    pub fn utilization(&self) -> f64 {
        1. / self.lambda
    }
}

impl std::fmt::Display for RayLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "исчерпана прочность по лучу, λ={:.8}, использование {:.6}, ",
            self.lambda,
            self.utilization()
        )?;
        match self.governing {
            Governing::Concrete { face, angle_rad } => write!(
                f,
                "сжатие бетона, грань {}, угол {:.3}°",
                if face < 0 { "−Z" } else { "+Z" },
                angle_rad.to_degrees()
            ),
            Governing::Steel { group, index } => write!(
                f,
                "арматура {}, грань {}, ряд {}",
                match group {
                    0 | 1 => "X",
                    2 | 3 => "Y",
                    _ => "наклонная",
                },
                if group % 2 == 0 { "−Z" } else { "+Z" },
                index + 1
            ),
        }
    }
}

/// Experimental start for outward steps of the Scalar trial search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RayPredictor {
    Off,
    Exact,
    Reuse,
    /// Reuse with an event-limited predictor and correction-based growth.
    Adaptive,
    /// Reuse on the outward path, then safeguarded strain Newton inside the bracket.
    Limit,
}
thread_local! {static PREDICTOR:std::cell::Cell<RayPredictor>=const{std::cell::Cell::new(RayPredictor::Limit)};}
/// Select per worker. No effect on reported capacity or final verification.
pub fn ray_predictor(value: RayPredictor) {
    PREDICTOR.set(value);
}
type Matrix = [[f64; 6]; 6];
type CachedTangent = std::cell::Cell<Option<(State, Matrix)>>;
impl Section {
    // Trial calls only. None is inconclusive, never a rejection.
    pub(super) fn trial_report(&self, target: Forces, stage: Stage) -> Option<StrengthReport> {
        pr::bump(pr::Pending);
        let _pending = pr::span(pr::PendingNs);
        // Establish a point on the same ray before attempting work control.
        // Partial-load solutions are never accepted as design-load equilibria.
        let compressed = [-0.005, -0.005, 0., 0., 0., 0.];
        let m = self.material(stage);
        let trial = self
            .newton(target.map(|x| 0.25 * x), m, compressed)
            .filter(Solution::passed)
            .and_then(|safe| {
                self.trace_by_work(
                    target,
                    stage,
                    0.25,
                    safe,
                    None,
                    super::MODE.get() == super::Displacement::Scalar,
                )
            });
        match trial {
            Some(StrengthReport::Equilibrium(v)) if v.passed() => {
                pr::bump(pr::RayAtLoad);
                Some(StrengthReport::Equilibrium(v))
            }
            Some(StrengthReport::Exhausted(limit))
                if limit.lambda > 0.
                    && limit.lambda <= limit.upper_lambda
                    && limit.upper_lambda < 1. - 1e-6
                    && limit.admissible.passed()
                    && !limit.exceeded.passed() =>
            {
                pr::bump(pr::RayConfirmed);
                Some(StrengthReport::Exhausted(limit))
            }
            Some(_) => {
                pr::bump(pr::RayBorder);
                None
            }
            None => {
                pr::bump(pr::RayFailed);
                None
            }
        }
    }

    /// Проверка ПС1. Продолжение по лучу запускается только при отказе
    /// исходного решателя. Err означает, что исходные данные некорректны
    /// либо нет подтверждения ни равновесия, ни предела на луче.
    pub fn strength_report(&self, load: Load, long: bool) -> Result<StrengthReport, String> {
        pr::bump(pr::Report);
        let _report = pr::span(pr::ReportNs);
        let target = self.target(load)?;
        let stage = if long {
            Stage::Sustained
        } else {
            Stage::Design
        };
        // Повторно используем состояния, уже полученные при дроблении нагрузки.
        let mut low = 0.;
        let mut safe = self.solution([0.; 6], 0.);
        let mut upper = None;
        let record = |k: f64, s: &Solution| {
            if upper.is_none() {
                if s.passed() {
                    low = k;
                    safe = s.clone();
                } else {
                    upper = Some((k, s.clone()));
                }
            }
        };
        if let Some(s) = self.solve_tracking(target, stage, None, record) {
            return Ok(StrengthReport::Equilibrium(s));
        }
        pr::bump(pr::Limit);
        let _limit = pr::span(pr::LimitNs);
        if low == 0. && upper.is_none() {
            if let Some(s) = self.solve(target.map(|x| x * 0.5), stage, None) {
                if s.passed() {
                    low = 0.5;
                    safe = s;
                } else {
                    upper = Some((0.5, s));
                }
            }
        }
        self.trace_by_work(target, stage, low, safe, upper, false)
            .or_else(|| {
                // На участке без смены ветвей равновесие почти однородно по P.
                // При отказе делим оставшийся от P/2 интервал пополам.
                // Масштабированные деформации служат только стартом для расчёта при P.
                let material = self.material(stage);
                let mut fraction = 0.5;
                for _ in 0..3 {
                    fraction = (1. + fraction) / 2.;
                    if let Some(part) = self.solve(target.map(|x| fraction * x), stage, None) {
                        let seed = part.q.map(|x| x / fraction);
                        if let Some(exact) = self.newton(target, material, seed) {
                            return Some(StrengthReport::Equilibrium(exact));
                        }
                    }
                }
                None
            })
            .ok_or_else(|| "ПС1: равновесие не подтверждено, предел по лучу не установлен".into())
    }

    fn governing(&self, q: State) -> Option<Governing> {
        if let Some((angle_rad, face)) = limit::governing(q.map(|v| v / (1. + 1e-9)), false) {
            return Some(Governing::Concrete { face, angle_rad });
        }
        let index = (0..self.rows.len()).max_by(|&a, &b| {
            self.strain_at(a, q)
                .abs()
                .total_cmp(&self.strain_at(b, q).abs())
        })?;
        let row = &self.rows[index];
        (self.strain_at(index, q).abs() > 25. + 1e-8).then_some(Governing::Steel {
            group: row.group,
            index: row.index,
        })
    }

    // При малой касательной жёсткости задаём w = v·q, где v — единичный
    // вектор нагрузки. Поперечная невязка F − v(v·F) даёт пять независимых
    // уравнений. Шестое задаёт w. Долю нагрузки возвращаем из v·F.
    fn work_tangent(&self, ray: &WorkRay, q: State) -> Matrix {
        let v = ray.direction;
        let k = ray.scale / 10.;

        // Only the state tangent enters the work constraint. Avoid
        // allocating area derivatives, retaining the original order of
        // moment conversions so a near-yield trial follows the same path.
        let mut j = self.predictor_matrix(q, ray.stage);
        for row in &mut j[3..] {
            for x in row {
                *x *= -self.h / 2000.;
                *x *= -2000. / self.h;
            }
        }
        for col in 0..6 {
            let d = k * v[col] - dot(v, std::array::from_fn(|i| j[i][col]));
            for i in 0..6 {
                j[i][col] += v[i] * d;
            }
        }
        j
    }

    // Differentiate the work constraint, not the load factor:
    // [(I-vvᵀ)J + kvvᵀ] dq/dw = kv. This remains usable on a load plateau.
    fn work_slope(&self, ray: &WorkRay, q: State, cache: &CachedTangent) -> Option<State> {
        let j = match cache.get() {
            Some((at, j)) if super::solver::norm(std::array::from_fn(|i| at[i] - q[i])) < 1e-4 => {
                pr::bump(pr::RayReuse);
                j
            }
            _ => self.work_tangent(ray, q),
        };
        let v = ray.direction;
        let slope = super::solver::linear(j, v.map(|x| x * (ray.scale / 10.)))?;
        if super::solver::norm(slope) > 50. || (dot(slope, v) - 1.).abs() > 1e-8 {
            return None;
        }
        Some(slope)
    }

    // Estimate branch crossings in the internal strain units (per mille).
    // For a repeated principal value, diagonalize the increment instead.
    fn event_step(&self, ray: &WorkRay, q: State, slope: State, proposed: f64) -> f64 {
        let m = ray.material;
        let mut step = proposed;
        let mut event = |strain: f64, rate: f64, threshold: f64| {
            if rate.abs() < 1e-12 {
                return;
            }
            let delta = (threshold - strain) / rate;
            if delta > 0. {
                // Step just through the predicted kink. Bound the reduction
                // to avoid a sequence of tiny steps near coincident events.
                step = step.min((1.08 * delta).max(0.65 * proposed));
            }
        };
        for i in 0..self.rows.len() {
            let e = self.strain_at(i, q);
            let de = self.strain_at(i, slope);
            event(e, de, m.rs / 200.);
            event(e, de, -m.rsc / 200.);
            event(e, de, 25.);
            event(e, de, -25.);
        }
        for sign in [-1., 1.] {
            let face = |x: State| {
                let a = x[0] + sign * x[3];
                let b = x[1] + sign * x[4];
                ((a + b) * 0.5, (a - b) * 0.5, (x[2] + sign * x[5]) * 0.5)
            };
            let (a, x, y) = face(q);
            let (da, dx, dy) = face(slope);
            let r = x.hypot(y);
            let dr = if r > 1e-12 {
                (x * dx + y * dy) / r
            } else {
                dx.hypot(dy)
            };
            for side in [-1., 1.] {
                let e = a + side * r;
                let de = da + side * dr;
                for threshold in [0., -600. * m.rb / m.eb, -1000. * m.eb0, -3.5] {
                    event(e, de, threshold);
                }
            }
        }
        step
    }

    #[cfg(test)]
    fn work_prediction(
        &self,
        ray: &WorkRay,
        q: State,
        step: f64,
        cache: &CachedTangent,
    ) -> Option<State> {
        let slope = self.work_slope(ray, q, cache)?;
        let seed = std::array::from_fn(|i| q[i] + step * slope[i]);
        (super::solver::norm(seed) <= 200.).then_some(seed)
    }

    fn work_step(
        &self,
        ray: &WorkRay,
        w: f64,
        seed: State,
        cache: Option<&CachedTangent>,
    ) -> Option<(f64, Solution)> {
        pr::bump(pr::RayWork);
        let v = ray.direction;
        let k = ray.scale / 10.;
        let project = |q: State, f: Forces| {
            let correction = k * (dot(v, q) - w) - dot(v, f);
            std::array::from_fn(|i| f[i] + v[i] * correction)
        };
        // The last accepted Newton evaluation usually has exactly this state.
        let last = std::cell::Cell::new(None);
        let response = |q| {
            let f = self.response(q, ray.material);
            last.set(Some((q, f)));
            project(q, f)
        };
        let tangent = |q| {
            let j = self.work_tangent(ray, q);
            if let Some(slot) = cache {
                slot.set(Some((q, j)));
            }
            j
        };
        let tol = 1e-10 + ray.scale * 5e-11;
        let q = self
            .newton_system([0.; 6], seed, tol, true, response, tangent)?
            .q;
        let f = match last.get() {
            Some((at, f)) if at == q => f,
            _ => self.response(q, ray.material),
        };
        let lambda = dot(v, f) / ray.scale;
        let residual = super::solver::norm(std::array::from_fn(|i| f[i] - ray.target[i] * lambda));
        (lambda.is_finite() && lambda > 0. && residual <= 1e-9 + lambda * ray.scale * 2e-10)
            .then(|| (lambda, self.solution(q, residual)))
    }

    // On a descending shoulder of the axial-displacement law, the
    // load multiplier is a poor continuation parameter. Extrapolate
    // the work secant to the first tensile strain bound. This only
    // selects a Newton seed. The full six resultants, material laws
    // and strain bounds are evaluated at the requested load.
    fn plateau_equilibrium(&self, ray: &WorkRay, a: State, b: State) -> Option<Solution> {
        pr::bump(pr::Plateau);
        let mut u = f64::INFINITY;
        for i in 0..self.rows.len() {
            let ea = self.strain_at(i, a);
            let eb = self.strain_at(i, b);
            if eb > ea && eb * 200. >= ray.material.rs {
                u = u.min((25. - ea) / (eb - ea));
            }
        }
        if !u.is_finite() || u < 1. {
            return None;
        }
        let seed = std::array::from_fn(|j| a[j] + u * (b[j] - a[j]));
        if super::solver::norm(seed) > 200. {
            return None;
        }
        let hit = self.newton(ray.target, ray.material, seed)?;
        pr::bump(pr::PlateauHit);
        Some(hit)
    }

    // Predict the remaining dyadic midpoints geometrically, only after an
    // uncorrected work step. No interpolated strain state is evidence of
    // equilibrium. Both endpoints must survive the full work solver unchanged.
    fn predict_bracket(
        &self,
        ray: &WorkRay,
        low: f64,
        safe: &Solution,
        high: f64,
        end: &Solution,
    ) -> Option<RayLimit> {
        pr::bump(pr::RayJump);
        let w = |q| dot(ray.direction, q);
        let (mut a, mut b) = (safe.q, end.q);
        for _ in 0..32 {
            let width = w(b) - w(a);
            let half = 0.5 * width;
            if half <= 0. {
                return None;
            }
            if half < 1e-7 {
                let (l, left) = self.work_step(ray, w(a), a, None)?;
                if left.q != a || !left.passed() || l < low || l >= 1. {
                    return None;
                }
                let (h, right) = self.work_step(ray, w(b), b, None)?;
                if right.q != b || right.passed() || h > high || h < l || h - l > l * 1e-8 {
                    return None;
                }
                let governing = self.governing(right.q)?;
                pr::bump(pr::RayJumpHit);
                return Some(RayLimit {
                    lambda: l,
                    admissible: left,
                    upper_lambda: h,
                    exceeded: right,
                    governing,
                });
            }
            // Same operation order as the reference bisection.
            let mid = std::array::from_fn(|i| a[i] + (b[i] - a[i]) * half / width);
            if self.solution(mid, 0.).passed() {
                a = mid;
            } else {
                b = mid;
            }
        }
        None
    }

    // Signed violation and derivative along the equilibrium path for one
    // fixed direction. The complete all-direction check still decides the side.
    fn strain_gap(&self, active: Governing, q: State, p: State) -> (f64, f64) {
        match active {
            Governing::Steel { index, .. } => {
                let e = self.strain_at(index, q);
                (
                    e.abs() - (25. + 1e-8),
                    e.signum() * self.strain_at(index, p),
                )
            }
            Governing::Concrete { face, angle_rad } => {
                let (s, c) = angle_rad.sin_cos();
                let compression = |x: State, t: f64| {
                    -((x[0] + t * x[3]) * c * c
                        + (x[1] + t * x[4]) * s * s
                        + (x[2] + t * x[5]) * s * c)
                        / (1. + 1e-9)
                };
                let t = face as f64;
                let (e, o) = (compression(q, t), compression(q, -t));
                let de = compression(p, t);
                if o <= 0. {
                    (e - 3.5, de)
                } else {
                    (
                        e * (e - 3.5) + 1.5 * o,
                        (2. * e - 3.5) * de + 1.5 * compression(p, -t),
                    )
                }
            }
        }
    }

    // Work on local copies so a failed Newton prediction cannot perturb
    // the original bracket or its dyadic fallback. Only work_step can
    // provide new endpoints. A trial at the limit alone is insufficient.
    fn strain_bracket(
        &self,
        ray: &WorkRay,
        mut low: f64,
        safe: &Solution,
        mut high: f64,
        end: &Solution,
    ) -> Option<RayLimit> {
        pr::bump(pr::LimitTry);
        let work = |s: &Solution| dot(ray.direction, s.q);
        let (mut a, mut b) = (safe.clone(), end.clone());
        let cache = CachedTangent::new(None);
        let mut right = true;
        let mut active = None;
        for _ in 0..7 {
            let at = if right { &b } else { &a };
            if right {
                // A witness is enough for the prediction. Re-select it at
                // every new violated endpoint, including changes of row.
                active = if b.compression_exceeded {
                    let (angle_rad, face) = limit::boundary(b.q.map(|x| x / (1. + 1e-9)), false)?;
                    Some(Governing::Concrete { face, angle_rad })
                } else {
                    self.governing(b.q)
                };
            }
            let slope = self.work_slope(ray, at.q, &cache)?;
            let (g, dg) = self.strain_gap(active?, at.q, slope);
            if dg <= 1e-10 || !dg.is_finite() {
                return None;
            }
            let (wa, wb) = (work(&a), work(&b));
            let root = work(at) - g / dg;
            // Seek opposite sides of the root to certify the interval.
            // Back off to the midpoint if a kink displaced the estimate.
            let offset = if right { -2e-8 } else { 2e-8 };
            let proposed = root + offset;
            let w = if proposed > wa && proposed < wb {
                proposed
            } else {
                (wa + wb) * 0.5
            };
            if !(wa < w && w < wb) {
                return None;
            }
            let seed = std::array::from_fn(|i| at.q[i] + (w - work(at)) * slope[i]);
            if super::solver::norm(seed) > 200. {
                return None;
            }
            pr::bump(pr::LimitStep);
            let (t, s) = self.work_step(ray, w, seed, Some(&cache))?;
            if !(low <= t && t <= high && wa < work(&s) && work(&s) < wb) {
                return None;
            }
            right = !s.passed();
            if right {
                high = t;
                b = s;
            } else {
                low = t;
                a = s;
            }
            if work(&b) - work(&a) < 2e-7 && high - low <= low * 1e-8 {
                let governing = self.governing(b.q)?;
                pr::bump(pr::LimitHit);
                return Some(RayLimit {
                    lambda: low,
                    admissible: a,
                    upper_lambda: high,
                    exceeded: b,
                    governing,
                });
            }
        }
        None
    }

    fn trace_by_work(
        &self,
        target: Forces,
        stage: Stage,
        mut low: f64,
        mut safe: Solution,
        mut upper: Option<(f64, Solution)>,
        predict: bool,
    ) -> Option<StrengthReport> {
        let _counter = pr::trace_steps();
        let method = if predict {
            PREDICTOR.get()
        } else {
            RayPredictor::Off
        };
        let cache = CachedTangent::new(None);
        pr::bump(pr::Trace);
        let _trace = pr::span(pr::TraceNs);
        let scale = target.iter().fold(0_f64, |a, x| a.hypot(*x));
        if !scale.is_finite() || scale <= 0. {
            return None;
        }
        let ray = WorkRay {
            target,
            scale,
            direction: target.map(|x| x / scale),
            material: self.material(stage),
            stage,
        };
        let work = |s: &Solution| dot(ray.direction, s.q);
        let mut step = upper.as_ref().map_or_else(
            || (work(&safe) * 0.2).max(0.1),
            |(_, end)| (work(end) - work(&safe)) * 0.5,
        );
        if step <= 0. {
            return None;
        }
        let mut tried_plateau = false;
        let mut attempted = false;
        let mut tried_limit = false;
        for _ in 0..100 {
            let from = work(&safe);
            let refining = upper.is_some();
            if refining {
                pr::bump(pr::RayBracket);
            }
            if method == RayPredictor::Limit && !tried_limit && step > 1e-6 {
                if let Some((hi, end)) = &upper {
                    if *hi < 1. && low > 0. && low <= *hi {
                        tried_limit = true;
                        if let Some(bound) = self.strain_bracket(&ray, low, &safe, *hi, end) {
                            return Some(StrengthReport::Exhausted(bound));
                        }
                    }
                }
            }
            let adaptive = !refining && method == RayPredictor::Adaptive;
            let slope = if refining || method == RayPredictor::Off {
                None
            } else {
                self.work_slope(&ray, safe.q, &cache)
            };
            if let (true, Some(p)) = (adaptive, slope) {
                let limited = self.event_step(&ray, safe.q, p, step);
                if limited < step {
                    pr::bump(pr::RayLimited);
                }
                step = limited;
            }
            let seed = if let Some((_, end)) = &upper {
                std::array::from_fn(|i| {
                    safe.q[i] + (end.q[i] - safe.q[i]) * step / (work(end) - from)
                })
            } else if from > 0. {
                safe.q.map(|x| x * (1. + step / from))
            } else {
                safe.q
            };
            let before = pr::steps();
            let mut prediction = None;
            let next = if refining || method == RayPredictor::Off {
                self.work_step(&ray, from + step, seed, None)
            } else {
                let save = matches!(
                    method,
                    RayPredictor::Reuse | RayPredictor::Adaptive | RayPredictor::Limit
                )
                .then_some(&cache);
                let candidate = slope
                    .map(|v| std::array::from_fn(|i| safe.q[i] + step * v[i]))
                    .filter(|q| super::solver::norm(*q) <= 200.);
                let hit = candidate.and_then(|trial| {
                    pr::bump(pr::RayPredict);
                    self.work_step(&ray, from + step, trial, save)
                        .filter(|(t, _)| *t + 1e-8 >= low)
                });
                if hit.is_some() {
                    prediction = candidate;
                }
                hit.or_else(|| {
                    pr::bump(pr::RayRetry);
                    self.work_step(&ray, from + step, seed, save)
                })
            };
            if !refining {
                pr::bump(pr::ForwardSteps);
                pr::forward_steps(before);
            }
            let Some((t, s)) = next else {
                step *= 0.5;
                if step < 1e-10 {
                    break;
                }
                continue;
            };
            if t >= 1. {
                let u = (1. - low) / (t - low);
                let start = std::array::from_fn(|i| safe.q[i] + u * (s.q[i] - safe.q[i]));
                if let Some(exact) = self.newton(target, ray.material, start) {
                    if exact.passed() {
                        return Some(StrengthReport::Equilibrium(exact));
                    }
                    step = (work(&exact) - from) * 0.5;
                    if step <= 0. {
                        return None;
                    }
                    upper = Some((1., exact));
                    continue;
                }
                step *= 0.5;
                continue;
            }
            if t + 1e-8 < low {
                // A small drop near the target is a reason for another
                // predictor, never an increase of the admissible residual.
                if !tried_plateau
                    && upper.is_none()
                    && low > 0.99
                    && s.passed()
                    && super::MODE.get() == super::Displacement::Axial
                {
                    tried_plateau = true;
                    if let Some(v) = self.plateau_equilibrium(&ray, safe.q, s.q) {
                        return Some(StrengthReport::Equilibrium(v));
                    }
                }
                step *= 0.5;
                continue;
            }
            let uncorrected = s.q == seed;
            if s.passed() {
                let mut growth = 1.5;
                if adaptive {
                    if let Some(predicted) = prediction {
                        let error =
                            super::solver::norm(std::array::from_fn(|i| s.q[i] - predicted[i]));
                        let travel =
                            super::solver::norm(std::array::from_fn(|i| s.q[i] - safe.q[i]))
                                .max(step);
                        let ratio = error / travel;
                        growth = if ratio < 0.015 {
                            2.5
                        } else if ratio < 0.12 {
                            1.95
                        } else if ratio < 0.4 {
                            1.5
                        } else {
                            1.1
                        };
                        if growth > 1.5 {
                            pr::bump(pr::RayGrowth);
                        }
                    } else {
                        growth = 1.;
                    }
                }
                low = t;
                safe = s;
                step *= growth;
            } else {
                upper = Some((t, s));
            }
            if let Some((hi, end)) = &upper {
                step = (work(end) - work(&safe)) * 0.5;
                if predict
                    && refining
                    && uncorrected
                    && !attempted
                    && step > 1e-6
                    && low > 0.
                    && low <= *hi
                    && *hi < 1.
                {
                    attempted = true;
                    if let Some(bound) = self.predict_bracket(&ray, low, &safe, *hi, end) {
                        return Some(StrengthReport::Exhausted(bound));
                    }
                }
                if step <= 0. {
                    break;
                }
                if step < 1e-7 && low > 0. && low < 1. && *hi >= low && hi - low <= low * 1e-8 {
                    let (upper_lambda, exceeded) = upper?;
                    return Some(StrengthReport::Exhausted(RayLimit {
                        lambda: low,
                        admissible: safe,
                        upper_lambda,
                        governing: self.governing(exceeded.q)?,
                        exceeded,
                    }));
                }
            }
        }
        None
    }
}

struct WorkRay {
    target: Forces,
    direction: Forces,
    scale: f64,
    material: super::Material,
    stage: Stage,
}

fn dot(x: State, y: State) -> f64 {
    (0..6).map(|i| x[i] * y[i]).sum()
}

use crate::layered::profile as pr;

// In uniform tension the two faces and both directions reach the steel
// limit together. Even on this flat part of the load path the work
// coordinate must still separate the admissible and exceeded states.
#[cfg(test)]
mod bracket_tests {
    use super::*;
    use crate::{BarRow, Settings, Shell};

    fn plate() -> Section {
        let shell = Shell::plate(
            300.,
            Settings {
                concrete: 5,
                ..Default::default()
            },
        );
        let rows = std::array::from_fn(|_| {
            vec![BarRow {
                area_cm2: 12.,
                cover_mm: 40.,
                diameter_mm: Some(20.),
            }]
        });
        Section::new(&shell, &rows).unwrap()
    }
    fn uniaxial_pair(e: f64) -> State {
        [e, e, 0., 0., 0., 0.]
    }

    #[test]
    fn scalar_limit_restores_two_equilibria_on_flat_branch() {
        let s = plate();
        for stage in [Stage::Design, Stage::Sustained] {
            let m = s.material(stage);
            let target = s.response(uniaxial_pair(23.), m).map(|v| 1.25 * v);
            let trace = |predict| {
                let lo = s.solution(uniaxial_pair(23.), 0.);
                let hi = s.solution(uniaxial_pair(26.), 0.);
                match s
                    .trace_by_work(
                        target,
                        stage,
                        0.79999999,
                        lo,
                        Some((0.80000001, hi)),
                        predict,
                    )
                    .unwrap()
                {
                    StrengthReport::Exhausted(v) => v,
                    _ => panic!("expected steel limit"),
                }
            };
            let reference = trace(false);
            // The work tangent is singular on this uniform yield plateau.
            // Limit must hand the untouched interval to the old solver.
            let previous = PREDICTOR.replace(RayPredictor::Limit);
            pr::reset();
            let recovered = trace(true);
            PREDICTOR.set(previous);
            #[cfg(feature = "profile")]
            {
                assert_eq!(pr::snapshot()["LimitTry"], 1);
                assert_eq!(pr::snapshot()["LimitHit"], 0);
            }
            assert_eq!(recovered.admissible.q, reference.admissible.q);
            assert_eq!(recovered.exceeded.q, reference.exceeded.q);
            pr::reset();
            let fast = trace(true);
            #[cfg(feature = "profile")]
            assert_eq!(pr::snapshot()["RayJumpHit"], 1);
            assert!(matches!(fast.governing, Governing::Steel { .. }));
            assert_eq!(reference.admissible.q, fast.admissible.q);
            assert_eq!(reference.exceeded.q, fast.exceeded.q);
            assert!(fast.admissible.passed() && !fast.exceeded.passed());
            for (fraction, end) in [
                (fast.lambda, fast.admissible),
                (fast.upper_lambda, fast.exceeded),
            ] {
                assert!((fraction - 0.8).abs() < 1e-10);
                let f = s.response(end.q, m);
                assert!(f
                    .iter()
                    .zip(target)
                    .all(|(a, b)| (a - fraction * b).abs() < 1e-7));
            }
        }
    }

    #[test]
    fn tangent_predicts_work_derivative_in_both_stages() {
        let s = plate();
        let q = [-0.8, -1.1, 0.12, 0.15, 0.07, -0.05];
        for stage in [Stage::Design, Stage::Sustained] {
            let material = s.material(stage);
            let target = s.response(q, material).map(|x| 1.5 * x);
            let scale = target.iter().fold(0_f64, |a, x| a.hypot(*x));
            let ray = WorkRay {
                target,
                scale,
                direction: target.map(|x| x / scale),
                material,
                stage,
            };
            let w = dot(q, ray.direction);
            let dw = 1e-4;
            let seed = s
                .work_prediction(&ray, q, dw, &CachedTangent::new(None))
                .unwrap();
            assert!((dot(ray.direction, seed) - w - dw).abs() < 1e-12);
            let (_, a) = s.work_step(&ray, w - dw, q, None).unwrap();
            let (_, b) = s.work_step(&ray, w + dw, q, None).unwrap();
            for i in 0..6 {
                let diff = (b.q[i] - a.q[i]) / (2. * dw);
                assert!(((seed[i] - q[i]) / dw - diff).abs() < 1e-5);
            }
            let cache = CachedTangent::new(Some((q, s.work_tangent(&ray, q))));
            assert_eq!(s.work_prediction(&ray, q, dw, &cache), Some(seed));
            // A matrix from a distant iterate must not be used.
            cache.set(Some(([0.; 6], [[0.; 6]; 6])));
            assert_eq!(s.work_prediction(&ray, q, dw, &cache), Some(seed));
            // Failed predictor must relinquish control to the old start.
            cache.set(Some((q, [[0.; 6]; 6])));
            assert!(s.work_prediction(&ray, q, dw, &cache).is_none());
        }
    }

    #[test]
    fn strain_gap_derivatives_follow_both_faces_and_steel() {
        let s = plate();
        let p = [-0.7, 0.2, 0.4, -0.5, -0.1, 0.3];
        let concrete = Governing::Concrete {
            face: 1,
            angle_rad: 0.31,
        };
        let steel = Governing::Steel { index: 0, group: 0 };
        for (active, q) in [
            (concrete, [-2.2, -1., 0.4, -0.9, -0.1, 0.2]),
            (concrete, [-0.7, -0.2, 0.4, -2.9, -0.1, 0.2]),
            (steel, uniaxial_pair(-25.)),
            (steel, uniaxial_pair(25.)),
        ] {
            let at = |h: f64| s.strain_gap(active, std::array::from_fn(|i| q[i] + h * p[i]), p);
            let numeric = (at(1e-5).0 - at(-1e-5).0) / 2e-5;
            assert!((numeric - at(0.).1).abs() < 1e-8);
        }
    }

    #[test]
    fn strain_newton_brackets_bending_with_two_equilibria() {
        let s = plate();
        for stage in [Stage::Design, Stage::Sustained] {
            let material = s.material(stage);
            let q = [-1.4, -0.8, 0.2, -2.1, -0.1, -0.2];
            let target = s.response(q, material).map(|x| 1.3 * x);
            let scale = target.iter().fold(0_f64, |a, x| a.hypot(*x));
            let ray = WorkRay {
                target,
                scale,
                direction: target.map(|x| x / scale),
                material,
                stage,
            };
            let w = dot(q, ray.direction);
            let (l, a) = s.work_step(&ray, w - 0.03, q, None).unwrap();
            let (h, b) = s.work_step(&ray, w + 0.03, q, None).unwrap();
            assert!(a.passed() && !b.passed() && l < h);
            let v = s.strain_bracket(&ray, l, &a, h, &b).unwrap();
            let Some(StrengthReport::Exhausted(reference)) =
                s.trace_by_work(target, stage, l, a, Some((h, b)), false)
            else {
                panic!("expected reference bending limit")
            };
            assert!(reference.lambda <= v.upper_lambda && v.lambda <= reference.upper_lambda);
            assert!(v.admissible.passed() && !v.exceeded.passed());
            assert!(matches!(v.governing, Governing::Concrete { .. }));
            assert!(v.lambda <= v.upper_lambda && v.upper_lambda - v.lambda <= v.lambda * 1e-8);
            assert!((v.lambda - 1. / 1.3).abs() < 1e-8);
            let dw = dot(ray.direction, v.exceeded.q) - dot(ray.direction, v.admissible.q);
            assert!(dw > 0. && dw < 2e-7);
            for (t, e) in [(v.lambda, v.admissible), (v.upper_lambda, v.exceeded)] {
                let f = s.response(e.q, material);
                assert!(f
                    .iter()
                    .zip(target)
                    .all(|(x, y)| (x - t * y).abs() <= 1e-9 + t * scale * 2e-10));
            }
        }
    }

    #[test]
    fn adaptive_limits_material_events_without_stalling() {
        let s = plate();
        let stage = Stage::Design;
        let material = s.material(stage);
        let ray = WorkRay {
            target: [1.; 6],
            direction: [0.; 6],
            scale: 1.,
            stage,
            material,
        };
        let rate = uniaxial_pair(1.);
        let yield_strain = material.rs / 200.;
        assert!(
            (s.event_step(&ray, uniaxial_pair(yield_strain - 0.8), rate, 1.) - 0.864).abs() < 1e-10
        );
        assert_eq!(
            s.event_step(&ray, uniaxial_pair(yield_strain - 0.01), rate, 1.),
            0.65
        );
        assert_eq!(s.event_step(&ray, uniaxial_pair(4.), rate, 1.), 1.);
        // At repeated eigenvalues a pure shear increment splits the pair.
        let shear = [0., 0., 2., 0., 0., 0.];
        assert!((s.event_step(&ray, uniaxial_pair(0.2), shear, 0.25) - 0.216).abs() < 1e-10);
    }

    #[test]
    fn interpolated_strain_alone_cannot_prove_a_ray_limit() {
        let s = plate();
        let stage = Stage::Design;
        let material = s.material(stage);
        let target = s.response(uniaxial_pair(23.), material).map(|v| 1.25 * v);
        let scale = target.iter().fold(0_f64, |a, x| a.hypot(*x));
        let ray = WorkRay {
            target,
            scale,
            direction: target.map(|x| x / scale),
            material,
            stage,
        };
        // This line crosses the steel bound but lacks the required Ny.
        let a = s.solution([24., 1., 0., 0., 0., 0.], 0.);
        let b = s.solution([26., 1., 0., 0., 0., 0.], 0.);
        assert!(a.passed() && !b.passed());
        assert!(s.predict_bracket(&ray, 0.5, &a, 0.9, &b).is_none());
    }
}
