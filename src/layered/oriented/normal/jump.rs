//! Пробная кинематика одной трещины. Единицы u и v — промилле.
//! Сдвиг является оценкой на открытой ветви, закон контакта здесь не задан.
use super::{Branch, NormalSearch, State};

#[derive(Clone, Copy)]
pub(super) struct Observation {
    pub p: [f64; 3],
    pub area: f64,
    pub t: f64,
    pub psi: f64,
}

#[derive(Default)]
struct Fit {
    xx: f64,
    xy: f64,
    yy: f64,
    bx: f64,
    by: f64,
    area: f64,
}

impl Fit {
    fn add(&mut self, a: f64, x: f64, y: f64, d: f64) {
        self.xx += a * x * x;
        self.xy += a * x * y;
        self.yy += a * y * y;
        self.bx += a * x * d;
        self.by += a * y * d;
        self.area += a;
    }
    fn solve(self, prior: [f64; 2], eps: f64, r: f64) -> [f64; 3] {
        if self.area == 0. {
            return [0.; 3];
        }
        let det = (self.xx * self.yy - self.xy * self.xy).max(0.);
        let trace = self.xx + self.yy;
        // Качество исходной системы до добавления условия по оболочке.
        let rank = if trace > 0. {
            4. * det / (trace * trace)
        } else {
            0.
        };
        let k = self.area * r;
        let yy = self.yy + k;
        let (bx, by) = (self.bx + k * prior[0], self.by + k * prior[1]);
        // Выпуклая задача с односторонним контактом и верхней границей
        // по полной положительной нормальной деформации на отметке контроля.
        let u = ((bx * yy - self.xy * by) / (det + k * (trace + k))).clamp(0., eps.max(0.));
        let v = (by - self.xy * u) / yy;
        [u, v, rank]
    }
}

// ε_nn и инженерная γ_nt для t = (−sin θ, cos θ).
fn strains(q: State, p: [f64; 3], z: f64) -> [f64; 2] {
    let [a, b, g] = p;
    let x = q[0] + z * q[3];
    let y = q[1] + z * q[4];
    let h = q[2] + z * q[5];
    [a * x + b * y + g * h, 2. * g * (y - x) + (a - b) * h]
}

pub(super) fn jump(
    rows: &[Observation],
    state: Branch,
    p: [f64; 3],
    t: f64,
    psi: f64,
    weight: f64,
) -> [f64; 3] {
    let [eps, shear] = strains(state.applied, p, t);
    let shear_crc = strains(state.after, p, t)[1];
    let mut fit = Fit::default();
    for row in rows {
        let [a, b, g] = row.p;
        let [l, m, h] = p;
        let c2 = (a * l + b * m + 2. * g * h).clamp(0., 1.);
        let cs = g * (l - m) + (b - a) * h;
        let [n, nt] = strains(state.applied, p, row.t);
        // Тождественно ψ_i (ε_si − sin²(α_i−θ) ε_tt,i).
        // Вдоль линии трещины оставляем непрерывную деформацию.
        let d = row.psi * (c2 * n + cs * nt);
        fit.add(row.area, c2, cs, d);
    }
    fit.solve([eps.max(0.) * psi, shear - 0.8 * shear_crc], eps, weight)
}

impl NormalSearch {
    /// Кинематический эксперимент. Вес условия по оболочке относительно
    /// суммарной площади растянутых рядов. Проверяем чувствительность отдельно.
    pub fn compatible_jump(&self, weight: f64) -> Result<Self, String> {
        if !(1e-8..=1e6).contains(&weight) {
            return Err("Недопустимый вес условия по оболочке".into());
        }
        Ok(Self {
            jump_weight: Some(weight),
            crossing_bars: false,
            ..self.clone()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn two_slopes_and_signed_slip() {
        let mut f = Fit::default();
        // Углы +45 и −45. При u = 0,6 и v = −0,2 удлинения 0,2 и 0,4.
        f.add(1., 0.5, 0.5, 0.2);
        f.add(1., 0.5, -0.5, 0.4);
        let [u, v, r] = f.solve([0.6, -0.2], 1., 0.1);
        assert!((u - 0.6).abs() < 1e-13 && (v + 0.2).abs() < 1e-13 && (r - 1.).abs() < 1e-13);
    }
    #[test]
    fn one_family_does_not_identify_slip() {
        let mut f = Fit::default();
        f.add(10., 1., 0., 1.5);
        let [u, v, r] = f.solve([1., -0.3], 1., 0.1);
        assert_eq!(u, 1.);
        assert_eq!(v, -0.3);
        assert_eq!(r, 0.);
    }
    #[test]
    fn projection_of_jump_equals_bar_extension_minus_continuous_tangent() {
        let q = [0.35, 1.22, -0.48, 0.1, -0.2, 0.01];
        let z = 0.7;
        for a in [0., 30., 90., 115.] {
            for theta in [0., 45., 130., 179.1] {
                let p = super::super::super::direction(theta);
                let [x, y, g] = p;
                let [en, nt] = strains(q, p, z);
                let et = strains(q, [y, x, -g], z)[0];
                let es = strains(q, super::super::super::direction(a), z)[0];
                let (s, c) = (a - theta).to_radians().sin_cos();
                assert!((es - s * s * et - c * c * en - c * s * nt).abs() < 1e-12);
            }
        }
    }
}
