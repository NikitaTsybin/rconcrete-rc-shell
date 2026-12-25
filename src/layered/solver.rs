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
fn sub(a: Forces, b: Forces) -> Forces {
    std::array::from_fn(|i| a[i] - b[i])
}
impl Section {
    pub(super) fn solution(&self, q: State, residual: f64) -> Solution {
        Solution {
            q,
            residual,
            compression_exceeded: limit::boundary(q.map(|e| e / (1. + 1e-9)), false).is_some(),
            steel_exceeded: self.rows.iter().any(|b| b.strain(q).abs() > 25. + 1e-8),
        }
    }
    pub(super) fn newton(&self, target: Forces, m: Material, q: State) -> Option<Solution> {
        let tol = 1e-9 + norm(target) * 2e-10;
        self.newton_system(
            target,
            q,
            tol,
            m.rbt == 0.,
            |x| self.response(x, m),
            |x| self.tangent(x, m),
        )
    }
    pub(super) fn newton_system(
        &self,
        target: Forces,
        mut q: State,
        tol: f64,
        cracked: bool,
        response: impl Fn(State) -> Forces,
        tangent: impl Fn(State) -> [[f64; 6]; 6],
    ) -> Option<Solution> {
        let mut f = response(q);
        for iter in 0..36 {
            let error = sub(target, f);
            let size = norm(error);
            if !size.is_finite() {
                return None;
            }
            if size <= tol {
                return Some(self.solution(q, size));
            }
            let mut j = tangent(q);
            if iter >= 14 || (q == [0.; 6] && cracked) {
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
                let mut a = j;
                for (i, row) in a.iter_mut().enumerate() {
                    row[i] += reg;
                }
                let Some(step) = linear(a, error) else {
                    continue;
                };
                let mut weight = 1.;
                for _ in 0..18 {
                    let trial = std::array::from_fn(|i| q[i] + weight * step[i]);
                    if norm(trial) <= 200. {
                        let next = response(trial);
                        if norm(sub(target, next)) < size * (1. - 1e-5 * weight) {
                            accepted = Some((trial, next));
                            break 'step;
                        }
                    }
                    weight *= 0.5;
                }
            }
            (q, f) = accepted?;
        }
        None
    }
    // Упругий старт от всех фактических рядов по двум осям. Сдвиг задаём
    // так, чтобы на гранях появилась сжатая диагональ, если это необходимо.
    pub(super) fn steel_seed(&self, target: Forces) -> State {
        let mut q = [0.; 6];
        for axis in 0..2 {
            let (mut a, mut b, mut d) = (0., 0., 0.);
            for r in self.rows.iter().filter(|r| r.axis() == axis) {
                let w = 20. * r.area;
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
    pub(super) fn solve(
        &self,
        target: Forces,
        stage: Stage,
        seed: Option<State>,
    ) -> Option<Solution> {
        self.solve_tracking(target, stage, seed, |_, _| {})
    }

    pub(super) fn solve_tracking(
        &self,
        target: Forces,
        stage: Stage,
        seed: Option<State>,
        mut record: impl FnMut(f64, &Solution),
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
            if let Some(s) = self.newton(target, m, q) {
                return Some(s);
            }
        }
        // Если площадки текучести мешают первому шагу, сначала ищем
        // начальное приближение с упругой сталью, как в предикторе.
        // Для принятия решения возвращаем обе действительные диаграммы.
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
        // Дробление пути — только для восстановления равновесия.
        let (mut t, mut dt, mut q) = (0., 0.25_f64, compressed);
        for _ in 0..48 {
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
