use super::*;
// Касательная служит для направления шага. Невязку всегда вычисляем
// по аналитическому интегралу. Учитываем и вращение главных направлений.
impl Section {
    pub(super) fn tangent(&self, q: State, m: Material) -> [[f64; 6]; 6] {
        pr::bump(pr::Tangents);
        let mut a = [[0.; 6]; 6];
        let mode = MODE.get();
        let add = |a: &mut [[f64; 6]; 6], t: f64, weight: f64, bar: Option<usize>| {
            let [ex, ey, g] = std::array::from_fn(|i| (q[i] + t * q[i + 3]) * 0.0005);
            let (c, x, y) = (ex + ey, ex - ey, g);
            let r = (x * x + y * y).sqrt();
            let (d, s) = if r > 1e-17 { (x / r, y / r) } else { (1., 0.) };
            let p = [(1. + d) * 0.5, (1. - d) * 0.5, s * 0.5];
            let l = [p[1], p[0], -p[2]];
            let w = [-p[2], p[2], d * 0.5];
            let (u, b1) = kernel::line(c + r, m, 1.);
            let (v, b2) = kernel::line(c - r, m, 1.);
            let z = if u == v && b1 == b2 {
                2. * u
            } else if r > 1e-17 {
                (u * (c + r) + b1 - v * (c - r) - b2) / r
            } else {
                u + v
            };
            let mut steel = [0.; 3];
            if let Some(idx) = bar {
                let e = 200. * self.strain_at(idx, q);
                if e > -m.rsc && e < m.rs {
                    steel = self.vector(idx);
                }
            }
            if let Some(idx) = bar.filter(|_| mode != Displacement::Full) {
                let axis = self.vector(idx);
                let mut k = std::array::from_fn(|i| {
                    std::array::from_fn(|j| u * p[i] * p[j] + v * l[i] * l[j] + z * w[i] * w[j])
                });
                project_matrix(&mut k, axis, q, t, m);
                for j in 0..3 {
                    let col = k.map(|row| row[j]);
                    for i in 0..3 {
                        let value = weight * 0.001 * (col[i] - 200000. * steel[i] * steel[j]);
                        a[i][j] += value;
                        a[i + 3][j] += value * t;
                        a[i][j + 3] += value * t;
                        a[i + 3][j + 3] += value * t * t;
                    }
                }
                return;
            }
            for i in 0..3 {
                for j in i..3 {
                    let value = weight
                        * 0.001
                        * (u * p[i] * p[j] + v * l[i] * l[j] + z * w[i] * w[j]
                            - 200000. * steel[i] * steel[j]);
                    a[i][j] += value;
                    a[i][j + 3] += value * t;
                    a[i + 3][j + 3] += value * t * t;
                }
            }
        };
        let mut knots = [0.; 20];
        let n = kernel::intervals(q, m, &mut knots);
        let mut lo = -1.;
        for &hi in &knots[..n] {
            let w = (hi - lo) * 0.5;
            let c = (lo + hi) * 0.5;
            if w > 2e-15 {
                let delta = w * 0.7745966692414834;
                for (t, f) in [(c - delta, 5.), (c, 8.), (c + delta, 5.)] {
                    add(&mut a, t, self.h * w * f / 18., None);
                }
            }
            lo = hi;
        }
        if mode != Displacement::Full {
            mirror(&mut a);
        }
        for (i, b) in self.rows.iter().enumerate() {
            add(&mut a, b.t, -0.1 * b.area, Some(i));
        }
        if mode == Displacement::Full {
            mirror(&mut a);
        }
        a
    }
}
fn mirror(a: &mut [[f64; 6]; 6]) {
    for i in 0..3 {
        for j in i..3 {
            a[j][i] = a[i][j];
            a[j + 3][i + 3] = a[i + 3][j + 3];
            a[j][i + 3] = a[i][j + 3];
            a[i + 3][j] = a[i][j + 3];
            a[j + 3][i] = a[i][j + 3];
        }
    }
}

use crate::layered::profile as pr;
