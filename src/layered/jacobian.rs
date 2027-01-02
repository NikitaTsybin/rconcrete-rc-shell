//! Касательная по шести деформациям и независимым площадям фактических рядов.
//! Координата на каждом обрезанном интервале u лежит в [-1,1].
use super::*;
type Mat = [[f64; 3]; 3];
const MU: [f64; 4] = [1., 0., 1. / 3., 0.];

/// Производные внешних компонент N, M по q в промилле, а также
/// по площадям арматуры в см²/м при фиксированных отметках.
pub struct Derivatives {
    pub state: [[f64; 6]; 6],
    /// Одна колонка на каждый ненулевой физический ряд в порядке Section::rows.
    pub bars: Vec<[f64; 6]>,
}

fn plane(q: State, i: usize) -> [f64; 3] {
    [
        (q[i] + q[i + 1]) * 0.0005,
        (q[i] - q[i + 1]) * 0.0005,
        q[i + 2] * 0.0005,
    ]
}
fn average(j: usize) -> f64 {
    if j.is_multiple_of(2) {
        1. / (j + 1) as f64
    } else {
        0.
    }
}

// Средние u^j n и u^j (I−nnᵀ)/r, n = d/r, d = (x,y) + (vx,vy)u.
// Вторая матрица записана как [xx,xy,yy].
fn moments(x: f64, y: f64, vx: f64, vy: f64) -> ([[f64; 2]; 3], [[f64; 3]; 4]) {
    let mut normal = [[0.; 2]; 3];
    let mut rot = [[0.; 3]; 4];
    let r = x.hypot(y);
    let v = vx.hypot(vy);
    let dot = x * vx + y * vy;
    if v < r * 0.125 {
        // Устойчивый ряд для 1/r³. Для почти равномерного состояния
        // первообразная с разностями на границах теряет значащие цифры.
        let a = -dot / (r * r);
        let b = (v / r).powi(2);
        let mut m = [0.; 6];
        let (mut prev, mut curr) = (0., 1.);
        for i in 0..=21 {
            for j in (i % 2..6).step_by(2) {
                m[j] += curr * average(i + j);
            }
            let n = (i + 1) as f64;
            (prev, curr) = (curr, ((2. * n + 1.) * a * curr - (n + 1.) * b * prev) / n);
        }
        let mut w = [0.; 4];
        for j in 0usize..4 {
            let product = |x1: f64, d1: f64, x2: f64, d2: f64| {
                (x1 * x2 * m[j] + (x1 * d2 + x2 * d1) * m[j + 1] + d1 * d2 * m[j + 2]) / r.powi(3)
            };
            rot[j] = [
                product(y, vy, y, vy),
                -product(x, vx, y, vy),
                product(x, vx, x, vx),
            ];
            w[j] = rot[j][0] + rot[j][2];
        }
        for j in 0..3 {
            normal[j] = [x * w[j] + vx * w[j + 1], y * w[j] + vy * w[j + 1]];
        }
        return (normal, rot);
    }
    // Локальная ось 1 параллельна производной девиатора.
    let (c, s) = (vx / v, vy / v);
    let a = dot / (v * v);
    let b = (vx * y - vy * x) / (v * v);
    let (l, h) = ((a - 1.).hypot(b), (a + 1.).hypot(b));
    let sum = (h + l) * 0.5;
    let diff = a / sum;
    // После деления по минимуму r нулевая точка может быть только концом.
    // В нём коэффициент перед логарифмом для разных ветвей стремится к нулю.
    let floor = 1e-15;
    let mut w = [0.; 4];
    w[0] = if sum > 1.01 {
        (1. / sum).atanh()
    } else {
        let y = b.abs().max(floor);
        0.5 * (((a + 1.) / y).asinh() - ((a - 1.) / y).asinh())
    };
    w[1] = diff - a * w[0];
    w[2] = (sum - 3. * a * w[1] - (a * a + b * b) * w[0]) * 0.5;
    w[3] = (diff - 5. * a * w[2] - 2. * (a * a + b * b) * w[1]) / 3.;
    let endpoint = |u: f64, d: f64| {
        if d < floor {
            [-u, 0.]
        } else {
            [(a + u) / d, b / d]
        }
    };
    let (left, right) = (endpoint(-1., l), endpoint(1., h));
    let mut last = [0., 0.];
    for j in 0usize..4 {
        // dn/du = v P e1. Первый столбец P через интегрирование
        // по частям, второй из симметрии и следа 1/r.
        let entry = |i: usize| {
            (0.5 * (right[i]
                - if j.is_multiple_of(2) {
                    left[i]
                } else {
                    -left[i]
                })
                - j as f64 * last[i])
                / v
        };
        let (xx, xy) = (entry(0), entry(1));
        let yy = w[j] / v - xx;
        rot[j] = [
            c * c * xx - 2. * c * s * xy + s * s * yy,
            c * s * (xx - yy) + (c * c - s * s) * xy,
            s * s * xx + 2. * c * s * xy + c * c * yy,
        ];
        if j < 3 {
            last = [a * w[j] + w[j + 1], b * w[j]];
            normal[j] = [c * last[0] - s * last[1], s * last[0] + c * last[1]];
        }
    }
    (normal, rot)
}

fn piece([a, x, y]: [f64; 3], [da, vx, vy]: [f64; 3], m: Material) -> [Mat; 3] {
    let r = x.hypot(y);
    let (e, b) = kernel::line(a + r, m, 1.);
    let (f, d) = kernel::line(a - r, m, 1.);
    let em = (e + f) * 0.5;
    let ed = (e - f) * 0.5;
    let cd = (b - d) * 0.5;
    if ed == 0. && cd == 0. {
        return std::array::from_fn(|j| {
            let v = em * MU[j];
            [[v, 0., 0.], [0., v, 0.], [0., 0., 0.5 * v]]
        });
    }
    let (n, p) = moments(x, y, vx, vy);
    std::array::from_fn(|j| {
        let [xx, xy, yy] = std::array::from_fn(|i| (ed * a + cd) * p[j][i] + ed * da * p[j + 1][i]);
        let u = em * MU[j];
        let (w, z) = (ed * n[j][0], ed * n[j][1]);
        [
            [u + w + 0.5 * xx, -0.5 * xx, 0.5 * (z + xy)],
            [-0.5 * xx, u - w + 0.5 * xx, 0.5 * (z - xy)],
            [0.5 * (z + xy), 0.5 * (z - xy), 0.5 * (u + yy)],
        ]
    })
}
impl Section {
    pub fn derivatives(&self, q: State, stage: Stage) -> Derivatives {
        self.derivatives_impl::<true>(q, stage)
    }

    // Same analytical stiffness in the internal moment convention of solver::iterate.
    pub(super) fn predictor_matrix(&self, q: State, stage: Stage) -> [[f64; 6]; 6] {
        self.derivatives_impl::<false>(q, stage).state
    }
    fn derivatives_impl<const EXTERNAL: bool>(&self, q: State, stage: Stage) -> Derivatives {
        let m = self.material(stage);
        let mut state = [[0.; 6]; 6];
        let mut bars = Vec::new();
        let base = plane(q, 0);
        let slope = plane(q, 3);
        let pos = |t: f64| std::array::from_fn(|i| base[i] + slope[i] * t);
        let mut add = |t: f64, w: f64, weight: f64, [a, b, d]: [Mat; 3]| {
            for i in 0..3 {
                for j in 0..3 {
                    let k0 = weight * 0.001 * a[i][j];
                    let k1 = t * k0 + w * weight * 0.001 * b[i][j];
                    let k2 = 2. * t * k1 - t * t * k0 + w * w * weight * 0.001 * d[i][j];
                    state[i][j] += k0;
                    state[i][j + 3] += k1;
                    state[i + 3][j] += k1;
                    state[i + 3][j + 3] += k2;
                }
            }
        };
        let mut knots = [0.; 20];
        let size = kernel::intervals(q, m, &mut knots);
        let mut lo = -1.;
        for &hi in &knots[..size] {
            let t = 0.5 * (lo + hi);
            let w = 0.5 * (hi - lo);
            lo = hi;
            if w <= 2e-15 {
                continue;
            }
            let k = piece(pos(t), slope.map(|v| w * v), m);
            add(t, w, self.h * w, k);
        }
        let sign = -self.h / 2000.;
        for (i, bar) in self.rows.iter().enumerate() {
            let mut k = piece(pos(bar.t), [0.; 3], m);
            let e = 200. * self.strain_at(i, q);
            let p = self.vector(i);
            super::project_matrix(&mut k[0], p, q, bar.t, m);
            if e > -m.rsc && e < m.rs {
                for u in 0..3 {
                    for v in 0..3 {
                        k[0][u][v] -= 200000. * p[u] * p[v];
                    }
                }
            }
            add(bar.t, 0., -0.1 * bar.area, k);
            if EXTERNAL {
                let df = self.bar_delta(i, q, m);
                bars.push(std::array::from_fn(|i| {
                    0.1 * df[i % 3] * if i < 3 { 1. } else { bar.t * sign }
                }));
            }
        }
        if EXTERNAL {
            for r in &mut state[3..] {
                for v in r {
                    *v *= sign;
                }
            }
        }
        Derivatives { state, bars }
    }
}
