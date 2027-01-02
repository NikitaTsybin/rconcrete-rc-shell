use super::*;
#[derive(Clone, Debug)]
pub struct Solution {
    pub q: State,
    pub residual: f64,
    pub compression_exceeded: bool,
    pub steel_exceeded: bool,
}
impl Solution {
    pub fn passed(&self) -> bool {
        !self.compression_exceeded && !self.steel_exceeded
    }
}

pub(super) fn linear(mut a: [[f64; 6]; 6], mut b: Forces) -> Option<State> {
    pr::bump(pr::Linear);
    for i in 0..6 {
        let j = (i..6).max_by(|&j, &k| a[j][i].abs().total_cmp(&a[k][i].abs()))?;
        a.swap(i, j);
        b.swap(i, j);
        if a[i][i].abs() < 1e-12 {
            return None;
        }
        for j in i + 1..6 {
            let x = a[j][i] / a[i][i];
            let pivot = a[i];
            for (v, p) in a[j][i + 1..].iter_mut().zip(&pivot[i + 1..]) {
                *v -= x * *p;
            }
            b[j] -= x * b[i];
        }
    }
    for i in (0..6).rev() {
        for j in i + 1..6 {
            b[i] -= a[i][j] * b[j];
        }
        b[i] /= a[i][i];
    }
    b.iter().all(|v| v.is_finite()).then_some(b)
}
pub(super) fn norm(r: Forces) -> f64 {
    r.into_iter()
        .map(|x| {
            if x.is_finite() {
                x.abs()
            } else {
                f64::INFINITY
            }
        })
        .fold(0., f64::max)
}
// For an unregularised Newton direction the derivative of
// ||F-R||² at zero is -2||F-R||². Fit a parabola through the
// unsuccessful trial. Keep the infinity norm for acceptance.
fn shorter_step(w: f64, error: Forces, next: Forces) -> f64 {
    let square = |v: Forces| v.iter().map(|x| x * x).sum::<f64>();
    let ratio = square(next) / square(error);
    let curvature = 2. * w + ratio - 1.;
    if !curvature.is_finite() || curvature <= 0. {
        return w * 0.5;
    }
    (w * w / curvature).clamp(w * 0.125, w * 0.5)
}

fn equilibrium_tolerance(target: Forces) -> f64 {
    1e-9 + norm(target) * 2e-10
}
fn sub(a: Forces, b: Forces) -> Forces {
    std::array::from_fn(|i| a[i] - b[i])
}
#[derive(Debug)]
enum Stop {
    Stalled(f64),
    Limit(f64),
}

impl Section {
    pub(super) fn solution(&self, q: State, residual: f64) -> Solution {
        Solution {
            q,
            residual,
            compression_exceeded: limit::boundary(q.map(|e| e / (1. + 1e-9)), false).is_some(),
            steel_exceeded: (0..self.rows.len()).any(|i| self.strain_at(i, q).abs() > 25. + 1e-8),
        }
    }
    pub(super) fn newton(&self, target: Forces, m: Material, q: State) -> Option<Solution> {
        let tol = equilibrium_tolerance(target);
        self.newton_system(
            target,
            q,
            tol,
            m.rbt == 0.,
            |x| self.response(x, m),
            |x| self.tangent(x, m),
        )
    }
    // На пробах покоординатного уменьшения площадей холодный старт
    // иногда медленно сходится к границе. Продлеваем близкое решение.
    pub(super) fn reduction_equilibrium(
        &self,
        target: Forces,
        m: Material,
        q: State,
    ) -> Option<Solution> {
        self.iterate::<true, false, 0>(
            target,
            q,
            equilibrium_tolerance(target),
            m.rbt == 0.,
            |x| self.response(x, m),
            |x| self.tangent(x, m),
        )
        .ok()
    }

    // Совместный поиск стартует из предыдущей точки. На границе смены
    // касательной разрешаем численный шаг и при остановке аналитического.
    pub(super) fn joint_equilibrium(
        &self,
        target: Forces,
        m: Material,
        q: State,
        recover: bool,
        cold_retry: bool,
    ) -> Option<Solution> {
        let sol = self.iterate::<false, true, 0>(
            target,
            q,
            equilibrium_tolerance(target),
            m.rbt == 0.,
            |x| self.response(x, m),
            |x| self.tangent(x, m),
        );
        // Даже при малой невязке смена ветви диаграммы может остановить
        // поиск шага раньше лимита итераций. Меняем только старт, один раз.
        // Решение всё равно должно удовлетворять исходному допуску.
        match sol {
            Ok(x) => Some(x),
            Err(_) if cold_retry => self.newton(target, m, [-0.005, -0.005, 0., 0., 0., 0.]),
            Err(Stop::Limit(r)) if recover && r <= 0.001 * norm(target) => {
                self.newton(target, m, [-0.005, -0.005, 0., 0., 0., 0.])
            }
            // При остановке поиска шага меняем старт только после выхода
            // за предел деформаций. Большую невязку не принимаем.
            Err(Stop::Stalled(r))
                if recover && r <= 0.001 * norm(target) && !self.solution(q, r).passed() =>
            {
                self.newton(target, m, [-0.005, -0.005, 0., 0., 0., 0.])
            }
            Err(_) => None,
        }
    }

    pub(super) fn newton_system(
        &self,
        target: Forces,
        q: State,
        tol: f64,
        cracked: bool,
        response: impl Fn(State) -> Forces,
        tangent: impl Fn(State) -> [[f64; 6]; 6],
    ) -> Option<Solution> {
        self.iterate::<false, false, 0>(target, q, tol, cracked, response, tangent)
            .ok()
    }

    // A failed predictor must return quickly to the unchanged cold solver.
    pub(super) fn warm_trial(
        &self,
        target: Forces,
        stage: Stage,
        q: State,
        initial: Option<Forces>,
    ) -> Option<Solution> {
        if pr::ten_steps() && pr::twenty_steps() {
            self.short_trial::<20, false>(target, stage, q, initial)
        } else if pr::ten_steps() {
            self.short_trial::<10, false>(target, stage, q, initial)
        } else {
            self.short_trial::<5, false>(target, stage, q, initial)
        }
    }
    // The cracked SLS predictor shares the paired experiment limit. The
    // predictor itself is the starting state, not the first correction.
    pub(super) fn sls_trial(
        &self,
        target: Forces,
        q: State,
        initial: Option<Forces>,
    ) -> Option<Solution> {
        if pr::start_mode() == pr::ServiceStart::Predict && pr::twenty_steps() {
            self.short_trial::<20, true>(target, Stage::Cracked, q, initial)
        } else if pr::start_mode() == pr::ServiceStart::Predict {
            self.short_trial::<10, true>(target, Stage::Cracked, q, initial)
        } else {
            self.short_trial::<5, true>(target, Stage::Cracked, q, initial)
        }
    }
    fn short_trial<const N: usize, const SLS: bool>(
        &self,
        target: Forces,
        stage: Stage,
        q: State,
        initial: Option<Forces>,
    ) -> Option<Solution> {
        // The predictor already evaluated the first state on the new layout.
        let m = self.material(stage);
        let first = std::cell::Cell::new(initial);
        match self.iterate_impl::<false, false, N>(
            target,
            q,
            equilibrium_tolerance(target),
            m.rbt == 0.,
            |x| first.take().unwrap_or_else(|| self.response(x, m)),
            |x| self.tangent(x, m),
            (N == 20 && pr::warm_mode() != pr::WarmMode::Twenty).then_some(stage),
        ) {
            Ok(sol) => Some(sol),
            Err(Stop::Stalled(_)) => {
                if SLS {
                    pr::bump(pr::SlsStepStall);
                } else {
                    pr::bump(pr::UlsStepStall);
                }
                None
            }
            Err(Stop::Limit(_)) => {
                if SLS {
                    pr::bump(pr::SlsStepLimit);
                } else {
                    pr::bump(pr::UlsStepLimit);
                }
                None
            }
        }
    }
    fn iterate<const EXTEND: bool, const REBUILD: bool, const WARM: usize>(
        &self,
        target: Forces,
        q: State,
        tol: f64,
        cracked: bool,
        response: impl Fn(State) -> Forces,
        tangent: impl Fn(State) -> [[f64; 6]; 6],
    ) -> Result<Solution, Stop> {
        self.iterate_impl::<EXTEND, REBUILD, WARM>(target, q, tol, cracked, response, tangent, None)
    }
    #[allow(clippy::too_many_arguments)]
    fn iterate_impl<const EXTEND: bool, const REBUILD: bool, const WARM: usize>(
        &self,
        target: Forces,
        mut q: State,
        tol: f64,
        cracked: bool,
        response: impl Fn(State) -> Forces,
        tangent: impl Fn(State) -> [[f64; 6]; 6],
        exact: Option<Stage>,
    ) -> Result<Solution, Stop> {
        pr::bump(pr::Starts);
        let mut f = response(q);
        let fast = WARM == 0 && exact.is_some() && pr::joint_search();
        let all_warm = WARM == 20 && exact.is_some() && pr::warm_mode() == pr::WarmMode::Analytic;
        let mut stagnant = 0usize;
        let mut previous = f64::INFINITY;
        const ANALYTIC_STEPS: usize = 14;
        const STEPS: usize = 36;

        let limit = if WARM > 0 {
            WARM + 1
        } else if EXTEND {
            3 * STEPS
        } else {
            STEPS
        };
        'iterations: for iter in 0..limit {
            let error = sub(target, f);
            let size = norm(error);
            if !size.is_finite() {
                return Err(Stop::Stalled(size));
            }
            if size <= tol {
                if WARM > 10 && iter > 10 {
                    pr::bump(if iter <= 14 {
                        pr::Hit11To14
                    } else {
                        pr::Hit15To20
                    });
                }
                if WARM >= 10 && iter > 5 {
                    pr::bump(pr::WarmLateHit);
                }
                pr::bump(pr::Success);
                return Ok(self.solution(q, size));
            }
            // Порог 0,1 % разрешает продолжение, но не принятие решения.
            if EXTEND && iter == STEPS && size > 0.001 * norm(target) {
                return Err(Stop::Stalled(size));
            }
            // Only exploratory unprojected ULS. None means unresolved,
            // never a capacity decision. The caller still tries other seeds
            // and requires a certified limit or full recovery.
            if fast {
                stagnant = if size >= previous * 0.995 {
                    stagnant + 1
                } else {
                    0
                };
                previous = size;
                if iter >= 8 && stagnant >= 3 && size > tol * 1000. {
                    pr::bump(pr::FastStall);
                    return Err(Stop::Stalled(size));
                }
            }
            pr::bump(pr::Steps);
            if WARM >= 10 && iter == 5 {
                pr::bump(pr::WarmExtraSteps);
            }
            if WARM > 0 && iter == WARM {
                return Err(Stop::Limit(size));
            }
            if WARM > 10 && iter >= 10 {
                if iter == 10 {
                    pr::bump(pr::BeyondTen);
                }
                if iter == ANALYTIC_STEPS {
                    pr::bump(pr::BeyondFourteen);
                }
                pr::bump(pr::ExtraCorrections);
            }
            // Warm trials use the actual stage, including sustained ULS and cracked SLS.
            // At the origin the tension cut-off has no unique tangent. A failed
            // analytical step also falls through to the central-difference reserve.
            let zero = q == [0.; 6] && cracked;
            let numeric = all_warm || iter >= ANALYTIC_STEPS || zero;
            if WARM > 0 && exact.is_some() && zero {
                pr::bump(pr::WarmZero);
            }
            if (all_warm || iter >= ANALYTIC_STEPS) && q != [0.; 6] {
                if let Some(stage) = exact {
                    let mat = if WARM > 0 {
                        pr::bump(if iter < ANALYTIC_STEPS {
                            pr::WarmExactEarly
                        } else {
                            pr::WarmExactLate
                        });
                        self.predictor_matrix(q, stage)
                    } else {
                        pr::bump(pr::ExactTry);
                        let _timer = pr::span(pr::ExactNs);
                        self.predictor_matrix(q, stage)
                    };
                    if let Some(step) = linear(mat, error) {
                        let mut weight = 1.;
                        let mut evaluated = false;
                        for probe in 0..(if fast { 7 } else { 4 }) {
                            let trial = std::array::from_fn(|i| q[i] + weight * step[i]);
                            if norm(trial) <= 200. {
                                evaluated = true;
                                pr::bump(pr::Line);
                                if WARM == 0 {
                                    pr::bump(pr::ExactProbes);
                                }
                                let next = response(trial);
                                let residual = sub(target, next);
                                if norm(residual) < size * (1. - 1e-5 * weight) {
                                    pr::bump(if WARM > 0 {
                                        pr::WarmExactHit
                                    } else {
                                        pr::ExactHit
                                    });
                                    if WARM == 0 && probe > 0 {
                                        pr::bump(pr::ExactReduced);
                                    }
                                    if probe >= 4 {
                                        pr::bump(pr::ExactExtra);
                                    }
                                    (q, f) = (trial, next);
                                    continue 'iterations;
                                }
                                if fast {
                                    weight = shorter_step(weight, error, residual);
                                    pr::bump(pr::Interp);
                                    continue;
                                }
                            }
                            weight *= if fast { 0.125 } else { 0.5 };
                        }
                        if WARM == 0 {
                            pr::bump(if evaluated {
                                pr::ExactRejected
                            } else {
                                pr::ExactOversize
                            });
                        }
                    } else if WARM == 0 {
                        pr::bump(pr::ExactSingular);
                    }
                    if WARM > 0 {
                        pr::bump(pr::WarmExactFallback);
                    }
                    // Late failures far from convergence proceed to the ray.
                    // Keep numerical differences near equilibrium and after
                    // a substantial reduction on the current branch.
                    if fast && size > tol * 1000. && (stagnant > 0 || iter >= 17) {
                        pr::bump(pr::ExactNoStep);
                        return Err(Stop::Stalled(size));
                    }
                }
            }
            let mut j = if numeric { [[0.; 6]; 6] } else { tangent(q) };
            if numeric {
                pr::bump(pr::Diff);
                if WARM == 0 && exact.is_some() {
                    pr::bump(pr::TrialDiff);
                    if iter >= ANALYTIC_STEPS {
                        pr::bump(pr::TrialLate);
                    }
                }
                let _diff = pr::span(pr::DiffNs);
                if iter >= ANALYTIC_STEPS {
                    pr::bump(pr::Late);
                }
                for k in 0..6 {
                    let delta = 1e-7 * (1. + q[k].abs());
                    let mut trial = q;
                    trial[k] += delta;
                    let plus = response(trial);
                    trial[k] = q[k] - delta;
                    let minus = response(trial);
                    for i in 0..6 {
                        j[i][k] = (plus[i] - minus[i]) / (2. * delta);
                    }
                }
            }
            let mut accepted = None;
            'step: for reg in [0., 1e-6, 1e-3, 1.] {
                if WARM > 0 && reg != 0. {
                    break;
                }
                let mut a = j;
                for (i, row) in a.iter_mut().enumerate() {
                    row[i] += reg;
                }
                let Some(step) = linear(a, error) else {
                    continue;
                };
                let mut weight = 1.;
                for probe in 0..(if WARM > 0 { 4 } else { 18 }) {
                    let trial = std::array::from_fn(|i| q[i] + weight * step[i]);
                    if norm(trial) <= 200. {
                        pr::bump(pr::Line);
                        if WARM == 0 && exact.is_some() {
                            pr::bump(pr::TrialLines);
                        }
                        let next = response(trial);
                        if norm(sub(target, next)) < size * (1. - 1e-5 * weight) {
                            accepted = Some((trial, next));
                            break 'step;
                        }
                        if fast && reg == 0. && probe < 5 && weight > 1e-4 {
                            let predicted = shorter_step(weight, error, sub(target, next));
                            pr::bump(pr::Interp);
                            if predicted < 0.49 * weight {
                                pr::bump(pr::InterpSkip);
                            }
                            weight = predicted;
                            continue;
                        }
                    }
                    weight *= 0.5;
                }
            }
            if REBUILD && accepted.is_none() && !numeric && iter + 1 == ANALYTIC_STEPS {
                continue;
            }
            (q, f) = accepted.ok_or(Stop::Stalled(size))?;
        }
        // Последнее принятое приращение тоже может привести к равновесию.
        if EXTEND {
            let size = norm(sub(target, f));
            if size <= tol {
                pr::bump(pr::Success);
                return Ok(self.solution(q, size));
            }
        }
        Err(Stop::Limit(norm(sub(target, f))))
    }
    // Упругий старт от всех фактических рядов по двум осям. Сдвиг задаём
    // так, чтобы на гранях появилась сжатая диагональ, если это необходимо.
    pub(super) fn steel_seed(&self, target: Forces) -> State {
        {
            let mut k = [[0.; 6]; 6];
            for (i, b) in self.rows.iter().enumerate() {
                let p = self.vector(i);
                let v: [f64; 6] = std::array::from_fn(|j| p[j % 3] * if j < 3 { 1. } else { b.t });
                for u in 0..6 {
                    for j in 0..6 {
                        k[u][j] += 20. * b.area * v[u] * v[j];
                    }
                }
            }
            if let Some(seed) = linear(k, target).filter(|x| norm(*x) <= 200.) {
                return seed;
            }
        }
        let mut q = [0.; 6];
        for axis in 0..2 {
            let (mut a, mut b, mut d) = (0., 0., 0.);
            // Block-diagonal projection of the elastic steel stiffness.
            // This seed also works for a singular six-component steel matrix.
            for (i, r) in self.rows.iter().enumerate() {
                let w = 20. * r.area * self.vector(i)[axis].powi(2);
                a += w;
                b += w * r.t;
                d += w * r.t * r.t;
            }
            let det = a * d - b * b;
            if det > 0. {
                q[axis] = (target[axis] * d - target[axis + 3] * b) / det;
                q[axis + 3] = (target[axis + 3] * a - target[axis] * b) / det;
            }
        }
        let shear = |t: f64| {
            let v = target[2] + 3. * target[5] * t;
            if v == 0. {
                return 0.;
            }
            let x = (q[0] + t * q[3]).max(0.);
            let y = (q[1] + t * q[4]).max(0.);
            (2. * (x * y).sqrt() + 0.1).copysign(v)
        };
        let (l, r) = (shear(-1.), shear(1.));
        q[2] = (l + r) * 0.5;
        q[5] = (r - l) * 0.5;
        q
    }
    // Если на направлении Ньютона работа невязки меняет знак,
    // уточняем нуль этой проекции. Для приёмки нужны все шесть уравнений.
    fn directional_equilibrium(
        &self,
        target: Forces,
        m: Material,
        mut q: State,
    ) -> Option<Solution> {
        pr::bump(pr::Direction);
        let _direction = pr::span(pr::DirectionNs);
        let tol = equilibrium_tolerance(target);
        let mut r = sub(target, self.response(q, m));
        for _ in 0..36 {
            pr::bump(pr::DirectionSteps);
            let size = norm(r);
            if !size.is_finite() {
                return None;
            }
            if size <= tol {
                return Some(self.solution(q, size));
            }
            let mut j = self.tangent(q, m);
            let step = linear(j, r).or_else(|| {
                for (i, row) in j.iter_mut().enumerate() {
                    row[i] += 1e-3;
                }
                linear(j, r)
            })?;
            let work = |v: Forces| v.iter().zip(step).map(|(x, y)| x * y).sum::<f64>();
            if work(r) <= 0. {
                return None;
            }
            let mut lo = 0.;
            // Как и в обычном поиске, не выходим из области пробных состояний.
            let mut hi = 1.0_f64;
            while norm(std::array::from_fn(|i| q[i] + hi * step[i])) > 200. {
                hi *= 0.5;
                if hi < 1. / ((1 << 18) as f64) {
                    return None;
                }
            }
            let trial = |t: f64| {
                let x = std::array::from_fn(|i| q[i] + t * step[i]);
                (x, sub(target, self.response(x, m)))
            };
            let mut next = trial(hi);
            if work(next.1) < 0. && norm(next.1) > tol {
                for _ in 0..12 {
                    let t = 0.5 * (lo + hi);
                    next = trial(t);
                    if work(next.1) > 0. {
                        lo = t;
                    } else {
                        hi = t;
                    }
                }
            }
            (q, r) = next;
        }
        (norm(r) <= tol).then(|| self.solution(q, norm(r)))
    }

    pub(super) fn solve(
        &self,
        target: Forces,
        stage: Stage,
        seed: Option<State>,
    ) -> Option<Solution> {
        self.solve_tracking(target, stage, seed, |_, _| {})
    }

    pub(super) fn primary(
        &self,
        target: Forces,
        stage: Stage,
        seed: Option<State>,
    ) -> Option<Solution> {
        self.primary_trial(target, stage, seed, false)
    }
    pub(super) fn primary_trial(
        &self,
        target: Forces,
        stage: Stage,
        seed: Option<State>,
        analytic: bool,
    ) -> Option<Solution> {
        let m = self.material(stage);
        if norm(target) == 0. {
            return Some(self.solution([0.; 6], 0.));
        }
        let compressed = [-0.005, -0.005, 0., 0., 0., 0.];
        let at_zero = [0.; 6];
        for q in seed
            .into_iter()
            .chain([compressed, at_zero, self.steel_seed(target)])
        {
            let sol = if analytic {
                self.iterate_impl::<false, false, 0>(
                    target,
                    q,
                    equilibrium_tolerance(target),
                    m.rbt == 0.,
                    |x| self.response(x, m),
                    |x| self.tangent(x, m),
                    Some(stage),
                )
                .ok()
            } else {
                self.newton(target, m, q)
            };
            if let Some(s) = sol {
                if analytic {
                    pr::bump(pr::TrialComplete);
                }
                return Some(s);
            }
        }
        None
    }
    pub(super) fn solve_tracking(
        &self,
        target: Forces,
        stage: Stage,
        seed: Option<State>,
        mut record: impl FnMut(f64, &Solution),
    ) -> Option<Solution> {
        pr::bump(pr::Tracking);
        let _tracking = pr::span(pr::TrackingNs);
        if let Some(s) = self.primary(target, stage, seed) {
            return Some(s);
        }
        let m = self.material(stage);
        let compressed = [-0.005, -0.005, 0., 0., 0., 0.];
        // Если площадки текучести мешают первому шагу, сначала ищем
        // начальное приближение с упругой сталью, как в предикторе.
        // Для принятия решения возвращаем обе действительные диаграммы.
        pr::bump(pr::Backup);
        let _backup = pr::span(pr::BackupNs);
        if matches!(stage, Stage::Design | Stage::Sustained) {
            let elastic = Material {
                rs: 1e8,
                rsc: 1e8,
                ..m
            };
            for q in [compressed, self.steel_seed(target)] {
                if let Some(s) = self
                    .newton(target, elastic, q)
                    .and_then(|trial| self.newton(target, m, trial.q))
                {
                    return Some(s);
                }
            }
        }
        // При смене сжатой диагонали норма невязки может временно
        // увеличиться. Для ПС1 пробуем выбирать шаг по работе невязки.
        if matches!(stage, Stage::Design | Stage::Sustained) {
            if let Some(s) = self.directional_equilibrium(target, m, compressed) {
                return Some(s);
            }
        }
        // Дробление пути — только для восстановления равновесия.
        pr::bump(pr::Continue);
        let _continue = pr::span(pr::ContinueNs);
        let (mut t, mut dt, mut q) = (0., 0.25_f64, compressed);
        for _ in 0..48 {
            pr::bump(pr::ContinueSteps);
            let next = (t + dt).min(1.);
            if let Some(v) = self.newton(target.map(|x| x * next), m, q) {
                if next == 1. {
                    return Some(v);
                }
                record(next, &v);
                q = v.q;
                t = next;
                dt *= 1.5;
            } else {
                dt *= 0.5;
                if dt < 1. / 1024. {
                    break;
                }
            }
        }
        None
    }
    /// Возвращает решение только для исходных усилий. Подробный результат
    /// диагностики при отказе доступен через strength_report.
    pub fn strength(&self, load: Load, long: bool) -> Result<Solution, String> {
        match self.strength_report(load, long)? {
            StrengthReport::Equilibrium(state) => Ok(state),
            StrengthReport::Exhausted(limit) => Err(format!(
                "ПС1 ({}): {limit}",
                if long {
                    "длительная"
                } else {
                    "полная"
                }
            )),
        }
    }
}

#[cfg(test)]
mod recovery_tests {
    use super::*;

    fn section() -> Section {
        let sh = Shell::plate(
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
        Section::new(&sh, &rows).unwrap()
    }

    fn diagonal(first: f64) -> [[f64; 6]; 6] {
        let mut j = [[0.; 6]; 6];
        for (i, row) in j.iter_mut().enumerate() {
            row[i] = 1.;
        }
        j[0][0] = first;
        j
    }

    #[test]
    fn short_search_checks_the_last_allowed_correction() {
        let s = section();
        let target = [1., 0., 0., 0., 0., 0.];
        let short = |tol| {
            s.iterate::<false, false, 5>(target, [0.; 6], tol, false, |q| q, |_| diagonal(2.))
        };
        let long = |tol| {
            s.iterate::<false, false, 10>(target, [0.; 6], tol, false, |q| q, |_| diagonal(2.))
        };
        assert!(short(1. / 32.).is_ok());
        assert!(matches!(short(1. / 64.), Err(Stop::Limit(_))));
        assert!(long(1. / 1024.).is_ok());
        assert!(matches!(long(1. / 2048.), Err(Stop::Limit(_))));
    }
    #[test]
    fn fitted_step_preserves_concrete_failure_and_full_residual() {
        let s = section();
        let load = [-4., 0., 0., 0., 0., 0.];
        pr::newton_search(true);
        pr::reset();
        let sol = s
            .iterate_impl::<false, false, 0>(
                load,
                [0.; 6],
                1e-9,
                false,
                |v| v,
                |_| diagonal(0.125),
                Some(Stage::Design),
            )
            .unwrap();
        assert_eq!(sol.q, load);
        assert!(sol.residual <= 1e-9 && sol.compression_exceeded && !sol.passed());
        #[cfg(feature = "profile")]
        assert_eq!(pr::snapshot()["InterpSkip"], 1);
        pr::newton_search(false);
    }

    #[test]
    fn slow_trial_defers_to_unchanged_full_solver() {
        let s = section();
        let load = [1., 0., 0., 0., 0., 0.];
        let q = [0.; 6];
        pr::newton_search(true);
        let slow = |_: State| diagonal(1000.);
        let fast = s.iterate_impl::<false, false, 0>(
            load,
            q,
            1e-9,
            false,
            |x| x,
            slow,
            Some(Stage::Design),
        );
        assert!(matches!(fast,Err(Stop::Stalled(r)) if r>0.9));
        let full = s.newton_system(load, q, 1e-9, false, |x| x, slow).unwrap();
        assert!(full.passed() && full.residual <= 1e-9 && (full.q[0] - 1.).abs() <= 1e-9);
        pr::newton_search(false);
    }

    #[test]
    fn stalled_trial_rebuilds_tangent_and_checks_limits() {
        let s = section();
        let q = [0.; 6];
        // Первые 13 шагов уменьшают ошибку вдвое. На 14-м неверный
        // знак производной исключает спуск, на 15-м включатся разности.
        let bad = |x: State| diagonal(if x[0] > -3.9994 { 2. } else { -2. });
        let load = [-4., 0., 0., 0., 0., 0.];
        assert!(s.newton_system(load, q, 1e-9, false, |x| x, bad).is_none());
        // Ранняя остановка не должна запускать перестройку.
        assert!(s
            .iterate::<false, true, 0>(load, q, 1e-9, false, |x| x, |_| diagonal(-2.))
            .is_err());
        let r = s
            .iterate::<false, true, 0>(load, q, 1e-9, false, |x| x, bad)
            .unwrap();
        assert!(r.residual <= 1e-9 && (r.q[0] + 4.).abs() <= 1e-9);
        assert!(r.compression_exceeded && !r.passed());
    }

    #[test]
    fn slow_trial_needs_full_accuracy_and_missing_root_is_rejected() {
        let s = section();
        let load = [1., 0., 0., 0., 0., 0.];
        let q = [1.5, 0., 0., 0., 0., 0.];
        let response = |mut v: State| {
            v[0] = 1. + v[0].powi(64);
            v
        };
        let tangent = |v: State| diagonal(64. * v[0].powi(63));
        assert!(s
            .newton_system(load, q, 1e-9, false, response, tangent)
            .is_none());
        let r = s
            .iterate::<true, false, 0>(load, q, 1e-9, false, response, tangent)
            .unwrap();
        assert!(r.residual <= 1e-9);
        assert!((response(r.q)[0] - 1.).abs() <= 1e-9);
        let missing = |_: State| [1.00001, 0., 0., 0., 0., 0.];
        assert!(s
            .iterate::<true, false, 0>(load, q, 1e-9, false, missing, tangent)
            .is_err());
    }
}

use crate::layered::profile as pr;

#[cfg(test)]
mod damping_tests {
    use super::*;
    #[test]
    fn recovers_quadratic_minimum_and_bounds_reduction() {
        assert_eq!(shorter_step(1., [1.; 6], [2.; 6]), 0.2);
        assert_eq!(shorter_step(1., [1.; 6], [100.; 6]), 0.125);
        assert_eq!(shorter_step(0.25, [1.; 6], [0.; 6]), 0.125);
        assert_eq!(shorter_step(0.5, [1.; 6], [f64::NAN; 6]), 0.25);
    }
    #[test]
    fn joint_is_default_and_override_is_local() {
        let saved = pr::joint_search();
        pr::newton_search(false);
        assert!(!pr::joint_search());
        assert!(std::thread::spawn(pr::joint_search).join().unwrap());
        pr::newton_search(saved);
    }
}
