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

impl Section {
    /// Проверка ПС1. Продолжение по лучу запускается только при отказе
    /// исходного решателя. Err означает, что исходные данные некорректны
    /// либо нет подтверждения ни равновесия, ни предела на луче.
    pub fn strength_report(&self, load: Load, long: bool) -> Result<StrengthReport, String> {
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
        self.trace_by_work(target, stage, low, safe, upper)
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
    fn work_step(&self, ray: &WorkRay, w: f64, seed: State) -> Option<(f64, Solution)> {
        let v = ray.direction;
        let k = ray.scale / 10.;
        let project = |q: State, f: Forces| {
            let correction = k * (dot(v, q) - w) - dot(v, f);
            std::array::from_fn(|i| f[i] + v[i] * correction)
        };
        let response = |q| project(q, self.response(q, ray.material));
        let tangent = |q| {
            let mut j = self.derivatives(q, ray.stage).state;
            for row in &mut j[3..] {
                for x in row {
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
        };
        let tol = 1e-10 + ray.scale * 5e-11;
        let q = self
            .newton_system([0.; 6], seed, tol, true, response, tangent)?
            .q;
        let f = self.response(q, ray.material);
        let lambda = dot(v, f) / ray.scale;
        let residual = super::solver::norm(std::array::from_fn(|i| f[i] - ray.target[i] * lambda));
        (lambda.is_finite() && lambda > 0. && residual <= 1e-9 + lambda * ray.scale * 2e-10)
            .then(|| (lambda, self.solution(q, residual)))
    }

    fn trace_by_work(
        &self,
        target: Forces,
        stage: Stage,
        mut low: f64,
        mut safe: Solution,
        mut upper: Option<(f64, Solution)>,
    ) -> Option<StrengthReport> {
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
        for _ in 0..100 {
            let from = work(&safe);
            let seed = if let Some((_, end)) = &upper {
                std::array::from_fn(|i| {
                    safe.q[i] + (end.q[i] - safe.q[i]) * step / (work(end) - from)
                })
            } else if from > 0. {
                safe.q.map(|x| x * (1. + step / from))
            } else {
                safe.q
            };
            let Some((t, s)) = self.work_step(&ray, from + step, seed) else {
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
                step *= 0.5;
                continue;
            }
            if s.passed() {
                low = t;
                safe = s;
                step *= 1.5;
            } else {
                upper = Some((t, s));
            }
            if let Some((hi, end)) = &upper {
                step = (work(end) - work(&safe)) * 0.5;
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
