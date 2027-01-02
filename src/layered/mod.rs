//! Проверка сечения слоистой оболочки с заданными физическими рядами.
pub use crate::{BarRow, Demand, Forces as Load, RowLayout, Settings, Shell};
use crate::{CrackPath, CONCRETE, STEEL};
mod capacity;
pub use capacity::{ray_predictor, Governing, RayLimit, RayPredictor, StrengthReport};
mod design;
pub(crate) use design::design_above;
mod jacobian;
mod service_gradient;
pub use jacobian::Derivatives;
pub use service_gradient::WidthGradient;
mod kernel;
mod limit;
pub use design::{design, Design};
pub mod oriented;
mod service;
mod solver;
mod tangent;
#[cfg(test)]
mod tests;
pub use service::{Crack, RowResult, Service, Width};
pub use solver::Solution;

/// Серединные εx, εy, γxy и приращения к верхней грани, все в промилле.
pub type State = [f64; 6];
type Forces = [f64; 6];

// Точное совпадение всех компонент, включая знак нуля. Близкие усилия
// могут лежать по разные стороны границы трещинообразования.
fn load_key(f: Load) -> [u64; 6] {
    let [x, y, xy] = f.n;
    let [mx, my, mxy] = f.m;
    [x, y, xy, mx, my, mxy].map(f64::to_bits)
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Stage {
    Design,
    Sustained,
    Before,
    Cracked,
}

#[derive(Clone, Copy)]
struct Material {
    rb: f64,
    rbt: f64,
    eb: f64,
    rs: f64,
    rsc: f64,
    eb0: f64,
    ebt0: f64,
}

fn concrete(e: f64, m: Material, beta: f64) -> f64 {
    let (r, ep, factor) = if e < 0. {
        (m.rb, m.eb0, beta)
    } else {
        (m.rbt, m.ebt0, 1.)
    };
    if r == 0. {
        return 0.;
    }
    let u = e.abs();
    let e1 = 0.6 * r / m.eb;
    // Площадка растяжения продолжена только для поиска равновесия до трещины.
    let stress = if u <= e1 {
        m.eb * u
    } else if u >= ep {
        r
    } else {
        r * (0.6 + 0.4 * (u - e1) / (ep - e1))
    };
    stress.copysign(e) * factor
}
#[derive(Clone, Copy, Debug)]
pub struct Row {
    pub group: usize,
    pub index: usize,
    pub area: f64,
    pub cover: f64,
    pub diameter: f64,
    /// Координата 2z/h относительно середины.
    pub t: f64,
}
impl Row {
    fn axis(&self) -> usize {
        self.group / 2
    }
    pub fn strain(&self, q: State) -> f64 {
        let j = self.axis();
        q[j] + self.t * q[j + 3]
    }
    fn stress(&self, q: State, m: Material) -> f64 {
        (200. * self.strain(q)).clamp(-m.rsc, m.rs)
    }
}
pub struct Section {
    h: f64,
    settings: Settings,
    rows: Vec<Row>,
    vectors: Vec<[f64; 3]>,
    within_area_limits: bool,
}
#[derive(Debug)]
pub struct Check {
    pub full: Solution,
    pub sustained: Solution,
    pub service: Service,
    pub within_area_limits: bool,
}
impl Check {
    pub fn passed(&self) -> bool {
        self.within_area_limits
            && self.full.passed()
            && self.sustained.passed()
            && self.service.passed()
    }
}
impl Section {
    /// Проверка фактических рядов. Для стены сначала учтите второй порядок
    /// в передаваемых усилиях и установите флаг second_order.
    pub fn new(shell: &Shell, layout: &RowLayout) -> Result<Self, String> {
        if shell.wall.is_some() && !shell.second_order {
            return Err(
                "Для стены передайте уже скорректированные усилия с признаком second_order".into(),
            );
        }
        let h = shell.thickness_mm;
        let settings = shell.settings;
        // Глубины задаются в RowLayout, исходные одиночные привязки здесь не используются.
        Settings {
            asbx: h / 4.,
            asby: h / 4.,
            astx: h / 4.,
            asty: h / 4.,
            ..settings
        }
        .validate(h)?;
        let mut rows = Vec::new();
        let mut within = true;
        let mut occupied = 0.;
        for (group, bars) in layout.iter().enumerate() {
            let mut sum = 0.;
            for (index, b) in bars.iter().enumerate() {
                let (a, d, diameter) = (
                    b.area_cm2,
                    b.cover_mm,
                    b.diameter_mm.unwrap_or(settings.diameter_mm),
                );
                if !(a.is_finite()
                    && a >= 0.
                    && d > 0.
                    && d < h * 0.5
                    && (6.0..=40.).contains(&diameter))
                {
                    return Err(format!("Недопустимый ряд в группе {group}, индекс {index}"));
                }
                if a == 0. {
                    continue;
                }
                sum += a;
                let t = (1. - 2. * d / h) * if group % 2 == 0 { -1. } else { 1. };
                rows.push(Row {
                    group,
                    index,
                    area: a,
                    cover: d,
                    diameter,
                    t,
                });
            }
            if sum <= 0. {
                return Err(format!("Нет арматуры в группе {group}"));
            }
            occupied += 0.1 * sum;
            within &= sum + 1e-10 >= settings.minimum_percent * h / 10.
                && sum <= settings.area_limit(h) + 1e-10;
        }
        if occupied >= h {
            return Err("Площадь стержней исчерпывает сечение".into());
        }
        Ok(Self {
            h,
            settings,
            vectors: rows
                .iter()
                .map(|r| {
                    if r.axis() == 0 {
                        [1., 0., 0.]
                    } else {
                        [0., 1., 0.]
                    }
                })
                .collect(),
            rows,
            within_area_limits: within,
        })
    }
    pub fn rows(&self) -> &[Row] {
        &self.rows
    }
    fn material(&self, stage: Stage) -> Material {
        let (_, rb, eb, ser, rt) = CONCRETE[self.settings.concrete];
        let (_, rs, rsc, s) = STEEL[self.settings.steel];
        let (rb, rbt, rs, rsc) = match stage {
            Stage::Design => (
                rb * self.settings.concrete_factors.multipliers(false)[0],
                0.,
                rs,
                rsc,
            ),
            Stage::Sustained => (
                rb * self.settings.concrete_factors.multipliers(true)[0],
                0.,
                rs,
                rs.min(500.),
            ),
            Stage::Before => (ser, rt, s, s),
            Stage::Cracked => (ser, 0., s, s),
        };
        Material {
            rb,
            rbt,
            eb,
            rs,
            rsc,
            eb0: 0.002,
            ebt0: 0.0001,
        }
    }
    // Во внутренней системе последние три компоненты нормированы на h/2.
    fn response(&self, q: State, m: Material) -> Forces {
        pr::bump(pr::Responses);
        let mut r = kernel::gross(q, self.h, m);
        for x in &mut r[3..] {
            *x *= 2000. / self.h;
        }
        for (i, bar) in self.rows.iter().enumerate() {
            let delta = self.bar_delta(i, q, m);
            for j in 0..3 {
                let f = 0.1 * bar.area * delta[j];
                r[j] += f;
                r[j + 3] += bar.t * f;
            }
        }
        r
    }
    /// Внутренние N (кН/м) и M (кН·м/м) для состояния в промилле.
    pub fn resultants(&self, q: State, stage: Stage) -> Load {
        let f = self.response(q, self.material(stage));
        Load {
            n: [f[0], f[1], f[2]],
            m: [f[3], f[4], f[5]].map(|x| -x * self.h / 2000.),
        }
    }
    fn target(&self, d: Load) -> Result<Forces, String> {
        let mut goal = [0.; 6];
        goal[..3].copy_from_slice(&d.n);
        goal[3..].copy_from_slice(&d.m.map(|x| -x * 2000. / self.h));
        if !goal.iter().all(|v| v.is_finite()) {
            return Err("Нечисловые усилия".into());
        }
        Ok(goal)
    }
    pub fn check(&self, d: Demand) -> Result<Check, String> {
        Ok(Check {
            full: self.strength(d.design, false)?,
            sustained: self.strength(d.design_long, true)?,
            service: self.service(d.normative, d.normative_long)?,
            within_area_limits: self.within_area_limits,
        })
    }
}

/// Модель вытеснения бетона. По умолчанию Scalar. Другие варианты служат для сравнения.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Displacement {
    Full,
    /// Subtract only the stress in the bar direction over its physical area.
    Axial,
    None,
    /// Вычитаем одноосную работу бетона в направлении стержня.
    Scalar,
    // Subtract plane stress and restore uniaxial concrete across the bar.
    Transverse,
}
thread_local! { static MODE: std::cell::Cell<Displacement>=const {std::cell::Cell::new(Displacement::Scalar)}; }
/// Устанавливает режим только в текущем потоке до следующей смены.
/// Новые потоки по умолчанию используют Scalar. Пул run_with_workers наследует режим вызывающего потока.
pub fn displacement(mode: Displacement) {
    MODE.set(mode);
}
fn removed(v: [f64; 3], p: [f64; 3]) -> [f64; 3] {
    match MODE.get() {
        Displacement::Scalar | Displacement::Transverse => unreachable!("strain required"),
        Displacement::Full => v,
        Displacement::None => [0.; 3],
        Displacement::Axial => {
            let s = p[0] * v[0] + p[1] * v[1] + 2. * p[2] * v[2];
            p.map(|x| x * s)
        }
    }
}
// p is work conjugate to engineering shear. Strains in q are per mille.
fn local_axis(p: [f64; 3], mode: Displacement) -> [f64; 3] {
    if mode == Displacement::Transverse {
        [p[1], p[0], -p[2]]
    } else {
        p
    }
}
fn epsilon(q: State, t: f64, p: [f64; 3]) -> f64 {
    (0..3).map(|k| p[k] * (q[k] + t * q[k + 3])).sum::<f64>() * 0.001
}
fn subtract(q: State, t: f64, p: [f64; 3], m: Material) -> [f64; 3] {
    let mode = MODE.get();
    match mode {
        Displacement::None => [0.; 3],
        Displacement::Scalar | Displacement::Transverse => {
            let a = local_axis(p, mode);
            let b = concrete(epsilon(q, t, a), m, 1.);
            if mode == Displacement::Scalar {
                a.map(|u| b * u)
            } else {
                let s = kernel::stress_at(q, t, m);
                std::array::from_fn(|i| s[i] - a[i] * b)
            }
        }
        _ => removed(kernel::stress_at(q, t, m), p),
    }
}
fn project_matrix(k: &mut [[f64; 3]; 3], p: [f64; 3], q: State, t: f64, m: Material) {
    let mode = MODE.get();
    if matches!(mode, Displacement::Scalar | Displacement::Transverse) {
        let a = local_axis(p, mode);
        let b = kernel::line(epsilon(q, t, a), m, 1.).0;
        for i in 0..3 {
            for j in 0..3 {
                let u = b * a[i] * a[j];
                k[i][j] = if mode == Displacement::Scalar {
                    u
                } else {
                    k[i][j] - u
                };
            }
        }
        return;
    }
    let [x, y, z] = k;
    for ((a, b), c) in x.iter_mut().zip(y).zip(z) {
        [*a, *b, *c] = removed([*a, *b, *c], p);
    }
}
use crate::layered::profile as pr;
pub mod profile;

#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn current_displacement() -> Displacement {
    MODE.get()
}
