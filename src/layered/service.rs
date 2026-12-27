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
pub struct RowResult {
    pub row: Row,
    pub full: Width,
    pub sustained: Width,
    pub long_mm: f64,
    pub short_mm: f64,
}
#[derive(Debug)]
pub struct Service {
    pub full: Solution,
    pub sustained: Solution,
    pub crack_full: Option<Crack>,
    pub crack_sustained: Option<Crack>,
    pub rows: Vec<RowResult>,
    pub long_mm: f64,
    pub short_mm: f64,
    pub utilization: f64,
    pub overstress: bool,
}
impl Service {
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
        let value = self.section.service_response(f)?;
        if self.values.len() < 64 {
            self.values.insert(key, value.clone());
        }
        Ok(value)
    }

    pub(super) fn service(&mut self, full: Load, sustained: Load) -> Result<Service, String> {
        let a = self.response(full).map_err(|s| format!("S. {s}"))?;
        let b = self.response(sustained).map_err(|s| format!("SL. {s}"))?;
        Ok(self.section.combine(a, b))
    }
}

fn onset(q: State) -> Option<(f64, i8)> {
    limit::boundary(q.map(|v| v * (1. + 1e-9)), true)
}

impl Section {
    // Уточняем одновременно шесть деформаций и множитель нагрузки.
    // На каждом шаге нормируем эпюру до первого достижения предела.
    fn ray(&self, offset: Forces, goal: Forces, initial: State) -> Option<(f64, Solution)> {
        let m = self.material(Stage::Before);
        let mut q = initial;
        let mut k = 1.;
        let tol = 1e-9 + goal.iter().map(|x| x.abs()).fold(0., f64::max) * 1e-10;
        for _ in 0..12 {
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
            let j = self.tangent(q, m);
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
    fn widths(&self, c: &Crack, applied: State) -> Vec<Width> {
        let m = self.material(Stage::Before);
        let mut total = [0.; 4];
        let mut perimeter = [0.; 4];
        for row in &self.rows {
            if row.strain(applied) > 0. {
                total[row.group] += row.area;
                perimeter[row.group] += row.area / row.diameter;
            }
        }
        self.rows
            .iter()
            .map(|row| {
                let j = row.axis();
                let sigma = row.stress(applied, m);
                let sigma_crc = row.stress(c.after.q, m);
                let mut out = Width {
                    sigma,
                    sigma_crc,
                    ..Width::default()
                };
                if sigma <= 0. {
                    return out;
                }
                let area = total[row.group];
                let d = crate::equivalent_diameter(area, perimeter[row.group]);
                let q = c.before.q;
                let high = q[j] + q[j + 3].abs();
                let low = q[j] - q[j + 3].abs();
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
                // Линейный переход из модели полос, деформации здесь в промилле.
                let opp = applied[j] - applied[j + 3].abs();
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
    fn service_response(&self, f: Load) -> Result<Response, String> {
        let goal = self.target(f)?;

        let valid = |s: &Solution| {
            s.passed()
                && self.rows.iter().all(|r| {
                    r.strain(s.q).abs() * 200. <= self.material(Stage::Before).rs * (1. + 1e-7)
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
        let mut seed = None;
        // Недостижимый пробный уровень ограничивает поиск, но не подтверждает трещину.
        if let Some((lambda, v)) = self.ray(offset, direction, seed0) {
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
        let after = self
            .solve(at(hi), Stage::Cracked, Some(before.q))
            .ok_or("ПС2: нет равновесия без растяжения бетона при λP")?;
        let applied = self
            .solve(goal, Stage::Cracked, Some(after.q))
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
            widths: self.widths(&c, applied.q),
            crack: Some(c),
            applied,
            overstress,
        })
    }
    pub fn service(&self, full: Load, sustained: Load) -> Result<Service, String> {
        let a = self.service_response(full).map_err(|s| format!("S. {s}"))?;
        let b = self
            .service_response(sustained)
            .map_err(|s| format!("SL. {s}"))?;
        Ok(self.combine(a, b))
    }

    fn combine(&self, a: Response, b: Response) -> Service {
        let mut long_mm = 0_f64;
        let mut short_mm = 0_f64;
        let rows = self
            .rows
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
