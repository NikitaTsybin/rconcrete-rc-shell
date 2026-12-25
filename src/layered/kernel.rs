//! Интегрирование по ветвям при постоянном β = 1. Деформации Plane в долях.
use super::{concrete, Forces, Material, State};

#[derive(Clone, Copy)]
struct Plane {
    a: f64,
    x: f64,
    y: f64,
}
impl Plane {
    fn from(q: &State, i: usize) -> Self {
        Self {
            a: (q[i] + q[i + 1]) * 0.0005,
            x: (q[i] - q[i + 1]) * 0.0005,
            y: q[i + 2] * 0.0005,
        }
    }
    fn advance(self, k: Self, t: f64) -> Self {
        Self {
            a: self.a + k.a * t,
            x: self.x + k.x * t,
            y: self.y + k.y * t,
        }
    }
    fn length(self) -> f64 {
        (self.x * self.x + self.y * self.y).sqrt()
    }
    fn scale(self, d: f64) -> Self {
        Self {
            a: self.a * d,
            x: self.x * d,
            y: self.y * d,
        }
    }
}

fn stress(p: Plane, m: Material) -> [f64; 3] {
    let r = p.length();
    let b = 1.;
    let s1 = concrete(p.a + r, m, b);
    let s2 = concrete(p.a - r, m, b);
    let s = (s1 + s2) * 0.5;
    let d = if r == 0. { 0. } else { (s1 - s2) * 0.5 / r };
    [s + d * p.x, s - d * p.x, d * p.y]
}

// Узлы смены ветви для обеих главных деформаций одновременно.
// (a(t)-e)² = x(t)²+y(t)². Добавляем также минимум r, включая смену осей при r=0.
fn cuts(p: Plane, k: Plane, m: Material, knots: &mut [f64; 20]) -> usize {
    let v = k.x * k.x + k.y * k.y;
    let u = p.x * k.x + p.y * k.y;
    let a = k.a * k.a - v;
    let mut n = 0;
    let mut push = |t: f64| {
        if t > -1. && t < 1. {
            knots[n] = t;
            n += 1;
        }
    };
    if v > 0. {
        push(-u / v);
    }
    let mut crossing = |e: f64| {
        let d = p.a - e;
        let b = d * k.a - u;
        let c = d * d - (p.x * p.x + p.y * p.y);
        let disc = b * b - a * c;
        if disc < 0. {
            return;
        }
        let q = -b - disc.sqrt().copysign(b);
        if a != 0. {
            push(q / a);
        }
        if q != 0. {
            push(c / q);
        }
    };
    for e in [-m.eb0, -0.6 * m.rb / m.eb, 0.] {
        crossing(e);
    }
    if m.rbt > 0. {
        crossing(0.6 * m.rbt / m.eb);
        crossing(m.ebt0);
    }
    knots[n] = 1.;
    n += 1;
    knots[..n].sort_unstable_by(f64::total_cmp);
    n
}

// Ветвь σ = K ε + B. При постоянном β обе сжатые ветви масштабируются одинаково.
pub(super) fn line(e: f64, m: Material, b: f64) -> (f64, f64) {
    let (r, e0, factor) = if e < 0. {
        (m.rb, m.eb0, b)
    } else {
        (m.rbt, m.ebt0, 1.)
    };
    if r == 0. {
        return (0., 0.);
    }
    let e1 = 0.6 * r / m.eb;
    if e.abs() <= e1 {
        (m.eb * factor, 0.)
    } else if e.abs() >= e0 {
        (0., r.copysign(e) * factor)
    } else {
        let slope = 0.4 * r / (e0 - e1);
        (slope * factor, (r - slope * e0) * e.signum() * factor)
    }
}

// Средние t^j / r(t) при t от −1 до +1 внутри текущего интервала.
// Для малого изменения радиуса ряд Лежандра избегает потери значащих цифр.
fn weights(p: Plane, k: Plane) -> [f64; 4] {
    let r = p.length();
    let v = k.length();
    let dot = p.x * k.x + p.y * k.y;
    if v < r * 0.125 {
        let a = -dot / (r * r);
        let b = v * v / (r * r);
        let mut w = [1., 0., 1. / 3., 0.];
        let (mut prev, mut cur) = (0., 1.);
        for i in 1..=18 {
            let n = i as f64;
            (prev, cur) = (cur, ((2. * n - 1.) * a * cur - (n - 1.) * b * prev) / n);
            let j = i % 2;
            w[j] += cur / (n + j as f64 + 1.);
            w[j + 2] += cur / (n + j as f64 + 3.);
        }
        return w.map(|x| x / r);
    }
    let x = dot / (v * v);
    let y = (p.x * k.y - p.y * k.x).abs() / (v * v);
    let c = x * x + y * y;
    let l = p.advance(k, -1.).length() / v;
    let h = p.advance(k, 1.).length() / v;
    let sum = (h + l) * 0.5;
    let diff = x / sum;
    let w0 = if sum > 1.01 {
        (1. / sum).atanh()
    } else {
        0.5 * (((x + 1.) / y).asinh() - ((x - 1.) / y).asinh())
    };
    let w1 = diff - x * w0;
    let w2 = (sum - 3. * x * w1 - c * w0) * 0.5;
    let w3 = (diff - 5. * x * w2 - 2. * c * w1) / 3.;
    [w0 / v, w1 / v, w2 / v, w3 / v]
}

// На интервале с неизменными ветвями вычисляем средние σ и tσ.
fn piece(p: Plane, k: Plane, m: Material) -> Forces {
    let r = p.length();
    let b = 1.;
    let (e1, c1) = line(p.a + r, m, b);
    let (e2, c2) = line(p.a - r, m, b);
    let em = (e1 + e2) * 0.5;
    let ed = (e1 - e2) * 0.5;
    let cm = (c1 + c2) * 0.5;
    let cd = (c1 - c2) * 0.5;
    let mut out = [0.; 6];
    let cross = p.x * k.y - p.y * k.x;
    if ed == 0. && cd == 0. || cross.abs() <= 1e-14 * r * r {
        // Постоянные главные оси либо одинаковая линейная ветвь у обеих осей.
        // Радиус не меняет знак внутри интервала после cuts.
        let s = stress(p, m);
        let dr = if r > 0. {
            (p.x * k.x + p.y * k.y) / r
        } else {
            0.
        };
        let ds = em * k.a + ed * dr;
        let skew = if r > 0. { ed * k.a / r } else { 0. };
        let dx = em * k.x + skew * p.x;
        let dy = em * k.y + skew * p.y;
        return [s[0], s[1], s[2], (ds + dx) / 3., (ds - dx) / 3., dy / 3.];
    }
    let w = weights(p, k);
    let r2 = r * r;
    let d = 2. * (p.x * k.x + p.y * k.y);
    let v2 = k.x * k.x + k.y * k.y;
    for j in 0..2 {
        let u = if j == 0 { 1. } else { 0. };
        let v = if j == 0 { 0. } else { 1. / 3. };
        let rad = r2 * w[j] + d * w[j + 1] + v2 * w[j + 2];
        let mean = em * (p.a * u + k.a * v) + cm * u + ed * rad;
        let a = em * u + (ed * p.a + cd) * w[j] + ed * k.a * w[j + 1];
        let b = em * v + (ed * p.a + cd) * w[j + 1] + ed * k.a * w[j + 2];
        let dx = p.x * a + k.x * b;
        let dy = p.y * a + k.y * b;
        out[j * 3..j * 3 + 3].copy_from_slice(&[mean + dx, mean - dx, dy]);
    }
    out
}

pub(super) fn intervals(q: State, m: Material, knots: &mut [f64; 20]) -> usize {
    cuts(Plane::from(&q, 0), Plane::from(&q, 3), m, knots)
}

pub(super) fn stress_at(q: State, t: f64, m: Material) -> [f64; 3] {
    stress(Plane::from(&q, 0).advance(Plane::from(&q, 3), t), m)
}

pub(super) fn gross(q: State, h: f64, m: Material) -> Forces {
    let mid = Plane::from(&q, 0);
    let tilt = Plane::from(&q, 3);
    let mut out = [0.; 6];
    if tilt.a == 0. && tilt.x == 0. && tilt.y == 0. {
        let s = stress_at(q, 0., m);
        for j in 0..3 {
            out[j] = s[j] * h;
        }
    } else {
        let mut knots = [0.; 20];
        let n = cuts(mid, tilt, m, &mut knots);
        let mut lo = -1.;
        for &hi in &knots[..n] {
            let w = (hi - lo) * 0.5;
            let t = (lo + hi) * 0.5;
            lo = hi;
            if w <= 2e-15 {
                continue;
            }
            let v = piece(mid.advance(tilt, t), tilt.scale(w), m);
            for i in 0..3 {
                out[i] += h * w * v[i];
                out[i + 3] += h * h / 2000. * w * (t * v[i] + w * v[i + 3]);
            }
        }
    }
    out
}
