//! Проверка предельной деформации по всем направлениям без угловой сетки.
use super::State;
fn face(q: State, sign: f64, side: f64) -> [f64; 3] {
    let [x, y, g] = std::array::from_fn(|i| sign * (q[i] + side * q[i + 3]));
    [(x + y) / 2., (x - y) / 2., g / 2.]
}

/// Для отчёта ищем первую точку достижения предела на луче деформаций.
/// Умножение q на положительный коэффициент сохраняет отношение деформаций
/// граней в каждом направлении. Критерий вдоль такого луча монотонен.
pub(super) fn governing(q: State, tension: bool) -> Option<(f64, i8)> {
    let mut hit = boundary(q, tension)?;
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..44 {
        let t = (lo + hi) / 2.;
        if let Some(p) = boundary(q.map(|v| v * t), tension) {
            hit = p;
            hi = t;
        } else {
            lo = t;
        }
    }
    let (angle, side) = hit;
    let (s, c) = angle.sin_cos();
    let bend = q[3] * c * c + q[4] * s * s + q[5] * s * c;
    let toward = if tension { bend } else { -bend };
    Some((
        angle,
        if toward * (side as f64) < 0. {
            -side
        } else {
            side
        },
    ))
}

/// Быстрый критерий для итераций. Возвращает любое нарушение, не обязательно определяющее.
/// При сжатии используем модуль с отрицательным знаком исходной деформации.
pub(super) fn boundary(q: State, tension: bool) -> Option<(f64, i8)> {
    let (sign, uniform, edge) = if tension {
        (1., 0.1, 0.15)
    } else {
        (-1., 2., 3.5)
    };
    let gap = edge - uniform;
    for side in [-1i8, 1] {
        let [a, x, y] = face(q, sign, side as f64);
        let [b, v, w] = face(q, sign, -(side as f64));
        let r = x.hypot(y);
        let alpha = if r > 0. { y.atan2(x) } else { w.atan2(v) };
        let hit = |u: f64| Some(((0.5 * u).rem_euclid(std::f64::consts::PI), side));
        if a + r >= edge {
            return hit(alpha);
        }
        if a + r < uniform {
            continue;
        }
        // e=a+r t, o=b+p t+s sqrt(1−t²), t=cos(2θ−alpha).
        // При фиксированном t выбираем тот знак синуса, где o больше.
        let (p, s) = if r > 0. {
            ((x * v + y * w) / r, (x * w - y * v) / r)
        } else {
            (v.hypot(w), 0.)
        };
        let val = |t: f64| {
            let e = a + r * t;
            let o = b + p * t + s.abs() * (1. - t * t).max(0.).sqrt();
            e * (e - edge) + gap * o
        };
        if val(1.) >= 0. {
            return hit(alpha);
        }
        if r == 0. {
            continue;
        }
        let lo = ((uniform - a) / r).clamp(-1., 1.);
        let angle = |t: f64| alpha + t.acos().copysign(s);
        if val(lo) >= 0. {
            return hit(angle(lo));
        }
        if s == 0. {
            continue;
        }
        // F(t) = A t²+B t+C+D sqrt(1−t²). Во внутренней выпуклой части
        // максимума нет. На каждом вогнутом краю F' убывает.
        let d = gap * s.abs();
        let a2 = 2. * r * r;
        let b1 = r * (2. * a - edge) + gap * p;
        let split = (1. - (d / a2).powf(2. / 3.)).max(0.).sqrt();
        let slope = |t: f64| (a2 * t + b1) * (1. - t * t).max(0.).sqrt() - d * t;
        for (mut l, mut h) in [(lo, -split), (lo.max(split), 1.)] {
            if l >= h {
                continue;
            }
            if val(l) >= 0. {
                return hit(angle(l));
            }
            if val(h) >= 0. {
                return hit(angle(h));
            }
            if slope(l) <= 0. || slope(h) >= 0. {
                continue;
            }
            for _ in 0..50 {
                let t = (l + h) * 0.5;
                if slope(t) > 0. {
                    l = t;
                } else {
                    h = t;
                }
            }
            if val(l.max(-1.)) >= 0. {
                return hit(angle(l));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn both_faces_beyond_limit() {
        for sign in [-1., 1.] {
            let (a, t) = governing([-2.225, 0., 0., sign * 0.175, 0., 0.], false).unwrap();
            assert!(a.sin().abs() < 1e-8);
            assert_eq!(t, -(sign as i8));
            // First face is over the limit along X, second governs along Y.
            let (a, t) = governing([-2., -3., 0., 2., -3., 0.], false).unwrap();
            assert!(a.cos().abs() < 1e-8);
            assert_eq!(t, 1);
            let (_, side) = governing([0.13, 0., 0., sign * 0.02, 0., 0.], true).unwrap();
            assert_eq!(side, sign as i8);
        }
    }
}
