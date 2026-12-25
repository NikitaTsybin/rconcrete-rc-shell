//! Deformation criterion for the first crack.
use crate::ndm::{Section, State};
pub type Boundary = (f64, State);
pub enum Trial {
    Clear(State),
    Crack(Boundary),
    Retry,
}

impl Section {
    /// На ветви трещинообразования e=β(κ). Находим Nint(κ)=N,
    /// затем берём Mint для того же состояния. Возвращаем долю момента.
    pub(crate) fn fixed_n(self, load: [f64; 2], rows: &[(f64, f64)]) -> Option<Boundary> {
        let target = 1000. * load[0];
        let at = |q: f64| {
            let k = -load[1].signum() * q / self.h;
            let e = self.beta_crack(k);
            let [n, m] = self.row_nm(e, k, rows, true);
            (
                n - target,
                m,
                State {
                    e,
                    k,
                    residual: (n - target).abs() / target.abs().max(1000.),
                },
            )
        };
        let (mut l, mut r) = (0., 0.00365);
        let (mut fl, mut fr) = (at(l).0, at(r).0);
        if fl < 0. || fr > 0. {
            return None;
        }
        for _ in 0..50 {
            let q = (l + (r - l) * fl / (fl - fr)).clamp(l + 0.05 * (r - l), r - 0.05 * (r - l));
            let (f, m, st) = at(q);
            if st.residual < 1e-10 {
                let fraction = m / 1e6 / load[1];
                return (fraction > 0. && fraction <= 1. + 1e-7).then_some((fraction, st));
            }
            if f > 0. {
                l = q;
                fl = f;
            } else {
                r = q;
                fr = f;
            }
        }
        None
    }
    /// Solve at P using a horizontal tensile plateau without the cracking cutoff.
    /// The compression/steel bounds still apply. The tangent of the added plateau is zero.
    pub(crate) fn trial_state(self, load: [f64; 2], rows: &[(f64, f64)]) -> Option<State> {
        let h = self.h;
        let b = h * 1000. * self.eb;
        let mut i = [b, 0., b / 12.];
        for &(a, z) in rows {
            let w = a * 100. * (200000. - self.eb);
            let u = z / h;
            i[0] += w;
            i[1] += w * u;
            i[2] += w * u * u;
        }
        let n = load[0] * 1000.;
        let m = -load[1] * 1e6 / h;
        let det = i[0] * i[2] - i[1] * i[1];
        let mut e = (n * i[2] - m * i[1]) / det;
        let mut q = (m * i[0] - n * i[1]) / det;
        let scale = n.abs().max(2. * m.abs()).max(h * self.rb).max(1000.);
        let at = |e: f64, q: f64| {
            let k = q / h;
            let [l, u] = self.bounds(k, false);
            if !(e >= l && e <= u) {
                return None;
            }
            let [f, g] = self.extended_nm(e, k, rows);
            let x = f - n;
            let y = -g / h - m;
            Some((x, y, x * x + 4. * y * y))
        };
        let mut r = at(e, q)?;
        for _ in 0..18 {
            if r.2 <= 1e-22 * scale * scale {
                return Some(State {
                    e,
                    k: q / h,
                    residual: r.2.sqrt() / scale,
                });
            }
            let [a, b0, c0] = self.tangent(e, q / h, rows, true);
            let b = b0 / h;
            let c = c0 / (h * h);
            let d = a * c - b * b;
            if d.partial_cmp(&0.) != Some(std::cmp::Ordering::Greater) {
                return None;
            }
            let de = (b * r.1 - c * r.0) / d;
            let dq = (b * r.0 - a * r.1) / d;
            let step = [1., 0.5, 0.25].into_iter().find_map(|w| {
                let ne = e + w * de;
                let nq = q + w * dq;
                let next = at(ne, nq)?;
                (next.2 < r.2).then_some((ne, nq, next))
            })?;
            (e, q, r) = step;
        }
        None
    }
    // At onset, the strain constraint eliminates the central strain.
    // The remaining scalar equation is Nint*M - Mint*N = 0, with positive load factor.
    fn onset(self, load: [f64; 2], rows: &[(f64, f64)], st: State) -> Option<Boundary> {
        let h = self.h;
        let n = load[0] * 1000.;
        let m = load[1] * 1e6 / h;
        let den = n * n + m * m;
        if den < 1e-14 {
            return None;
        }
        let at = |q: f64| {
            let k = q / h;
            let e = self.beta_crack(k);
            let [lo, hi] = self.bounds(k, false);
            if e < lo - 1e-13 || e > hi + 1e-13 {
                return None;
            }
            let [x, y] = self.row_nm(e, k, rows, true);
            let f = x * m - y / h * n;
            let lambda = (x * n + y / h * m) / den;
            let error = f.abs() / (den * lambda.abs()).max(1e-20);
            Some((
                f,
                lambda,
                State {
                    e,
                    k,
                    residual: error,
                },
            ))
        };
        let mut q0 = 0.;
        let (mut f0, l0, t0) = at(q0)?;
        if l0 > 1e-12 && t0.residual <= 1e-13 {
            return Some((l0, t0));
        }
        let side = if st.k != 0. {
            st.k.signum()
        } else {
            -f0.signum()
        };
        let mut q1 = side * (st.k.abs() * h).clamp(0.00015, 0.0008);
        let mut left = -0.00365;
        let mut right = 0.00365;
        for _ in 0..18 {
            let (f1, l1, t1) = at(q1)?;
            if t1.residual <= 1e-13 {
                return (l1 > 1e-12 && l1 <= 1. + 1e-8).then_some((l1, t1));
            }
            if f1 * f0 < 0. {
                left = q1.min(q0);
                right = q1.max(q0)
            }
            let mut next = q1 - f1 * (q1 - q0) / (f1 - f0);
            if !(next > left && next < right) {
                if f1 * f0 < 0. {
                    next = (q0 + q1) * 0.5
                } else {
                    return None;
                }
            }
            q0 = q1;
            f0 = f1;
            q1 = next;
        }
        None
    }
    pub fn strain_trial(self, load: [f64; 2], rows: &[(f64, f64)]) -> Trial {
        let Some(t) = self.trial_state(load, rows) else {
            return Trial::Retry;
        };
        // beta_crack(k) is the central strain allowed at this curvature. For
        // full tension it solves max=0.00015-0.00005*min/max at the limit.
        if t.e < self.beta_crack(t.k) - 2e-11 {
            return Trial::Clear(t);
        }
        if let Some(b) = self.onset(load, rows, t) {
            return Trial::Crack(b);
        }
        Trial::Retry
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn sec() -> Section {
        Section {
            h: 300.,
            ab: 40.,
            at: 40.,
            rb: 29.,
            eb: 36000.,
            rt: 2.1,
            rs: 500.,
            rsc: 500.,
        }
    }
    #[test]
    fn extended_plateau_has_constant_stress() {
        let s = sec();
        for k in [-1e-6, 0., 1e-6] {
            let [n, m] = s.extended_nm(0.001, k, &[]);
            assert!((n - 630000.).abs() < 1e-6 && m.abs() < 1e-5);
        }
    }
    #[test]
    fn fully_tensioned_and_mixed() {
        let s = sec();
        let rows = [(10., -110.), (10., 110.)];
        for q in [
            0., 0.00002, 0.00009, 0.000149, 0.00015, 0.000151, 0.00025, 0.00049,
        ] {
            for sign in [-1., 1.] {
                let k = sign * q / s.h;
                let e = s.beta_crack(k);
                let a = e + q / 2.;
                let b = e - q / 2.;
                assert!((a - (0.00015 - 0.00005 * b.max(0.) / a)).abs() < 1e-15);
                for scale in [0.99, 1., 1.01] {
                    let [n, m] = s.row_nm(e, k, &rows, true);
                    let load = [scale * n / 1000., scale * m / 1e6];
                    let trial = s.strain_trial(load, &rows);
                    match trial {
                        Trial::Clear(_) => assert!(scale < 1.),
                        Trial::Crack((l, p)) => {
                            assert!(scale >= 1.);
                            assert!((l * scale - 1.).abs() < 1e-8);
                            assert!((p.e - e).abs() < 1e-11)
                        }
                        Trial::Retry => panic!("retry q={q} sign={sign} scale={scale}"),
                    }
                }
            }
        }
    }
}
