//! Проекция точки (−scale,…,−scale) на полупространства задачи добора.
//! Двойственный метод активного набора. В базисе до четырёх нормалей.
use super::{dot, Areas, Cuts};
use std::array::from_fn;

#[derive(Default)]
struct Basis {
    ids: Vec<usize>,
    lambda: Vec<f64>,
}

// Разложение нормали g = z + Aᵀ h. Вектор z ортогонален активным
// ограничениям. Два прохода ортогонализации для близких направлений.
fn split(set: &Basis, cuts: &Cuts, mut g: Areas) -> Option<(Areas, Areas)> {
    let n = set.ids.len();
    let mut q = [[0.; 4]; 4];
    let mut r = [[0.; 4]; 4];
    let mut h = [0.; 4];
    for i in 0..=n {
        let mut v = if i < n { cuts.0[set.ids[i]].0 } else { g };
        for _ in 0..2 {
            for j in 0..i {
                let c = dot(q[j], v);
                if i < n {
                    r[j][i] += c;
                } else {
                    h[j] += c;
                }
                v = from_fn(|k| v[k] - c * q[j][k]);
            }
        }
        if i == n {
            g = v;
            break;
        }
        let length = dot(v, v).sqrt();
        if length < 1e-11 {
            return None;
        }
        r[i][i] = length;
        q[i] = v.map(|x| x / length);
    }
    for i in (0..n).rev() {
        h[i] = (h[i] - (i + 1..n).map(|j| r[i][j] * h[j]).sum::<f64>()) / r[i][i];
    }
    Some((g, h))
}

impl Cuts {
    pub(super) const TOL: f64 = 1e-9;

    pub(in crate::layered::design) fn active_step(
        &mut self,
        scale: f64,
        lo: Areas,
        hi: Areas,
    ) -> Option<Areas> {
        self.add_bounds(lo, hi);
        let mut x = [-scale; 4];
        let mut set = Basis::default();
        let tol = Self::TOL;
        // Превышение лимита итераций означает отказ шага. Незавершённое
        // решение не передаём наружу как допустимое.
        for _ in 0..64 {
            let (mut worst, mut index) = (tol, None);
            for (i, (g, b, _)) in self.0.iter().enumerate() {
                let e = dot(*g, x) - b;
                if e > worst {
                    worst = e;
                    index = Some(i);
                }
            }
            let Some(i) = index else {
                let p = from_fn(|j| x[j].clamp(lo[j], hi[j]));
                return (p.iter().all(|v| v.is_finite())
                    && self.0.iter().all(|(g, b, _)| dot(*g, p) <= b + 4. * tol))
                .then_some(p);
            };
            if set.ids.contains(&i) {
                return None;
            }
            let (g, b, _) = self.0[i];
            let mut entering = 0.;
            loop {
                let (z, h) = split(&set, self, g)?;
                let zz = dot(z, z);
                let mut t = if zz > 1e-22 && set.ids.len() < 4 {
                    (dot(g, x) - b).max(0.) / zz
                } else {
                    f64::INFINITY
                };
                let mut leave = None;
                for (j, &l) in set.lambda.iter().enumerate() {
                    if h[j] > 1e-12 && l / h[j] < t {
                        t = l / h[j];
                        leave = Some(j);
                    }
                }
                if !t.is_finite() {
                    return None;
                }
                x = from_fn(|k| x[k] - t * z[k]);
                entering += t;
                for (j, l) in set.lambda.iter_mut().enumerate() {
                    *l = (*l - t * h[j]).max(0.);
                }
                if let Some(j) = leave {
                    set.ids.remove(j);
                    set.lambda.remove(j);
                } else {
                    set.ids.push(i);
                    set.lambda.push(entering);
                    break;
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coincident_constraints_with_box_and_known_minimum() {
        let mut cuts = Cuts::default();
        for _ in 0..3 {
            cuts.add([-1., -1., 0., 0.], -5.);
            cuts.add([-2., -2., 0., 0.], -9.);
        }
        let x = cuts.active_step(10., [0.; 4], [2., 9., 8., 8.]).unwrap();
        assert!(x
            .into_iter()
            .zip([2., 3., 0., 0.])
            .all(|(a, b)| (a - b).abs() < 1e-8));
    }

    #[test]
    fn incompatible_half_spaces_do_not_produce_a_step() {
        let mut cuts = Cuts::default();
        cuts.add([-1., -1., 0., 0.], -5.);
        cuts.add([1., 1., 0., 0.], 4.);
        assert!(cuts.active_step(10., [0.; 4], [8.; 4]).is_none());
    }

    #[test]
    fn active_constraints_at_stagnation() {
        // Локальные ограничения из двух остановившихся задач. В обеих
        // точках нулевой шаг нарушает условие длительного раскрытия.
        for (scale, lo, planes) in [
            (
                7.7924783,
                [0., -11.9298276, 0., -1.5154042],
                [
                    (
                        1.000357424,
                        [0.007991076, -0.023025764, -0.000074037, -0.002660406],
                    ),
                    (
                        0.998395607,
                        [-0.020303424, -0.022381532, -0.000099872, -0.002124234],
                    ),
                    (
                        0.999999496,
                        [0.000429712, -0.000366110, 0.000037921, -0.031330427],
                    ),
                    (
                        0.996940761,
                        [0.000448489, -0.000379914, 0.000034830, -0.031220375],
                    ),
                ],
            ),
            (
                14.3127157,
                [-4.7160754, 0., -2.6431435, 0.],
                [
                    (
                        0.998316997,
                        [-0.007544534, 0.001265819, -0.008054795, -0.006980994],
                    ),
                    (
                        0.998528762,
                        [-0.017570710, 0.000039120, -0.002719815, -0.000109849],
                    ),
                    (
                        0.999636281,
                        [-0.007308702, 0.009589850, -0.008085626, -0.007062703],
                    ),
                    (
                        1.000677714,
                        [-0.007345627, 0.009017436, -0.008069066, -0.007105785],
                    ),
                ],
            ),
        ] {
            let mut first = None;
            for reverse in [false, true] {
                let mut cuts = Cuts::default();
                let mut ordered = planes;
                if reverse {
                    ordered.reverse();
                }
                for (r, g) in ordered {
                    cuts.add(g, r * (1. - r) - 2e-5);
                }
                let x = cuts.active_step(scale, lo, [100.; 4]).unwrap();
                for (r, g) in planes {
                    assert!(dot(g, x) <= r * (1. - r) - 2e-5 + 1e-10);
                }
                if let Some(y) = first {
                    assert!(x
                        .into_iter()
                        .zip(y)
                        .all(|(a, b): (f64, f64)| (a - b).abs() < 1e-8));
                }
                first = Some(x);
            }
        }
    }
}
