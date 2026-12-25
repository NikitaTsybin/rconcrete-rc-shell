//! Чувствительность раскрытия для физического ряда на текущей ветви.
//! Производные по четырём групповым площадям при неизменных диаметрах.
//! На стыке рядов используется левый предел, при смене диаметра нужен пересчёт.
use super::*;
type A = [f64; 4];
type Q = [State; 4];
#[derive(Debug)]
pub struct WidthGradient {
    pub long: A,
    pub short: A,
}

impl Section {
    fn partials(&self, q: State, stage: Stage, force: State) -> Option<(Q, State)> {
        let d = self.derivatives(q, stage);
        let mut cols = [[0.; 6]; 4];
        for (r, b) in self.rows.iter().zip(d.bars) {
            cols[r.group] = b;
        }
        for col in &mut cols {
            *col = solver::linear(d.state, col.map(|v| -v))?;
        }
        Some((cols, solver::linear(d.state, force)?))
    }
    fn width_partials(
        &self,
        load: Load,
        applied: State,
        crack: Option<&Crack>,
        widths: Vec<&Width>,
    ) -> Option<Vec<A>> {
        let mut grad = vec![[0.; 4]; self.rows.len()];
        let Some(c) = crack else {
            return Some(grad);
        };
        let goal = std::array::from_fn(|i| {
            if c.path == CrackPath::FixedN && (i < 3) != c.axial_only {
                0.
            } else if i < 3 {
                load.n[i]
            } else {
                load.m[i - 3]
            }
        });
        let (mut before, db) = self.partials(c.before.q, Stage::Before, goal)?;
        let (mut after, da) = self.partials(c.after.q, Stage::Cracked, goal)?;
        let (full, _) = self.partials(applied, Stage::Cracked, [0.; 6])?;
        let (sn, cs) = c.angle_rad.sin_cos();
        let normal = |q: State, t: f64| {
            let e = |i: usize| q[i] + t * (c.face as f64) * q[i + 3];
            cs * cs * e(0) + sn * sn * e(1) + cs * sn * e(2)
        };
        let g = |q: State| {
            if normal(c.before.q, -1.) > 0. {
                (2. * normal(c.before.q, 1.) - 0.15) * normal(q, 1.) + 0.05 * normal(q, -1.)
            } else {
                normal(q, 1.)
            }
        };
        if g(db).abs() < 1e-12 {
            return None;
        }
        for k in 0..4 {
            let dl = -g(before[k]) / g(db);
            for j in 0..6 {
                before[k][j] += dl * db[j];
                after[k][j] += dl * da[j];
            }
        }
        let m = self.material(Stage::Before);
        let transition = 600. * m.rbt / m.eb;
        let q = c.before.q;
        for (i, (r, w)) in self.rows.iter().zip(widths).enumerate() {
            if w.sigma <= 0. {
                continue;
            }
            let last = self.rows.iter().rev().find(|x| x.group == r.group)?;
            let axis = r.axis();
            let sign = if q[axis + 3] >= 0. { 1. } else { -1. };
            let near = |z: State| z[axis] + sign * z[axis + 3];
            let far = |z: State| z[axis] - sign * z[axis + 3];
            let hi = near(q);
            let lo = far(q);
            let area = w.tension_area;
            let d = w.equivalent_diameter;
            let h = if hi <= 0. {
                0.
            } else if lo >= 0. {
                self.h
            } else {
                self.h * hi / (hi - lo)
            };
            let eff = h.max(2. * r.cover).min(self.h / 2.);
            let opp = applied[axis] - applied[axis + 3].abs();
            let ds = |q: State, v: State| {
                if (200. * r.strain(q)).abs() < m.rs {
                    200. * r.strain(v)
                } else {
                    0.
                }
            };
            for k in 0..4 {
                let darea = if r.group == k && last.strain(applied) > 0. {
                    1.
                } else {
                    0.
                };
                let dd = d / area * (1. - d / last.diameter) * darea;
                let dh = if h > 2. * r.cover && h < self.h / 2. {
                    self.h * (hi * far(before[k]) - lo * near(before[k])) / (hi - lo).powi(2)
                } else {
                    0.
                };
                let raw = 5. * eff * d / area;
                let dl = if raw <= (10. * d).max(100.) {
                    if d > 10. {
                        10. * dd
                    } else {
                        0.
                    }
                } else if raw >= (40. * d).min(400.) {
                    if d < 10. {
                        40. * dd
                    } else {
                        0.
                    }
                } else {
                    raw * (dh / eff + dd / d - darea / area)
                };
                let dphi = if opp < 0. && opp > -transition {
                    0.2 * (full[k][axis] - applied[axis + 3].signum() * full[k][axis + 3])
                        / transition
                } else {
                    0.
                };
                // ψσ = max(0,2σ, σ − 0,8 max(σcrc,0)).
                let dsig = ds(applied, full[k]);
                let dprod = if w.sigma_crc >= w.sigma {
                    0.2 * dsig
                } else if w.sigma_crc > 0. {
                    dsig - 0.8 * ds(c.after.q, after[k])
                } else {
                    dsig
                };
                grad[i][k] = 0.5 / 200000.
                    * (w.psi * w.sigma * (dl * w.phi3 + w.spacing * dphi)
                        + w.spacing * w.phi3 * dprod);
            }
        }
        Some(grad)
    }

    /// Градиенты раскрытия по площадям X−, X+, Y−, Y+.
    /// Приращение каждой группы относится к её последнему заполненному ряду.
    /// Предшествующие ряды фиксированы. При смене ряда или диаметра
    /// необходимо пересчитать состояние и производные.
    /// При вырожденной касательной производная не выдаётся.
    pub fn service_gradient(
        &self,
        full: Load,
        sustained: Load,
    ) -> Result<(Service, Vec<WidthGradient>), String> {
        let v = self.service(full, sustained)?;
        let gradients = self.width_gradient(full, sustained, &v)?;
        Ok((v, gradients))
    }

    // Используем уже найденные состояния на трёх стадиях нагружения.
    pub(crate) fn width_gradient(
        &self,
        full: Load,
        sustained: Load,
        v: &Service,
    ) -> Result<Vec<WidthGradient>, String> {
        let a = self
            .width_partials(
                full,
                v.full.q,
                v.crack_full.as_ref(),
                v.rows.iter().map(|r| &r.full).collect(),
            )
            .ok_or("Нет касательной S")?;
        let b = self
            .width_partials(
                sustained,
                v.sustained.q,
                v.crack_sustained.as_ref(),
                v.rows.iter().map(|r| &r.sustained).collect(),
            )
            .ok_or("Нет касательной SL")?;
        let grads = a
            .into_iter()
            .zip(b)
            .map(|(x, y)| WidthGradient {
                long: y.map(|v| 1.4 * v),
                short: std::array::from_fn(|j| x[j] + 0.4 * y[j]),
            })
            .collect();
        Ok(grads)
    }
}
