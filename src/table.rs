//! Precomputed one-metre strip contours for intermediate ULS trials.
thread_local! { static SCREEN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }
pub(crate) fn screening() -> bool {
    SCREEN.get()
}
pub(crate) fn during_search<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            SCREEN.set(self.0);
        }
    }
    let _guard = Restore(SCREEN.replace(true));
    f()
}
use crate::ndm::Section;
use std::{cell::RefCell, rc::Rc};

pub(crate) const ROWS: usize = 8;
const STEPS: usize = 128;
#[derive(Clone, Copy, PartialEq)]
struct Key([f64; 8 + ROWS]);
#[derive(Clone, Copy)]
struct Point {
    concrete: [f64; 2],
    force: [f64; ROWS],
}
struct Contour {
    key: Key,
    sides: [Vec<Point>; 2],
}
thread_local! {
    static CACHE:RefCell<Vec<Rc<Contour>>>=const{RefCell::new(Vec::new())};
}
#[cfg(test)]
pub fn clear() {
    POLYS.with(|q| q.borrow_mut().clear());
    CACHE.with(|v| v.borrow_mut().clear());
}

// Follow each bound from uniform compression through bending to uniform
// tension. A continuous axial-force bracket is sufficient for screening.
// The final acceptance is always independent of this polygon.
fn plane(sec: Section, sign: f64, i: usize) -> (f64, f64) {
    let h = sec.h;
    let d = h - if sign > 0. { sec.ab } else { sec.at };
    let t = i as f64 / STEPS as f64;
    if i <= STEPS {
        let k = -sign * 0.0035 * t / h;
        (sec.beta(k), k)
    } else if i <= 2 * STEPS {
        let q = (2. - t) * 0.0035 / h + (t - 1.) * 0.0285 / d;
        (q * h * 0.5 - 0.0035, -sign * q)
    } else {
        let q = (3. - t) * 0.0285 / d;
        (0.025 - q * (d - h * 0.5), -sign * q)
    }
}
impl Contour {
    fn new(key: Key, sec: Section, rows: &[(f64, f64)]) -> Self {
        let sides = [1., -1.].map(|sign| {
            (0..=3 * STEPS)
                .map(|i| {
                    let (e, k) = plane(sec, sign, i);
                    let mut force = [0.; ROWS];
                    for (slot, &(_, z)) in force.iter_mut().zip(rows) {
                        let eps = e + k * z;
                        *slot = 100. * (sec.steel(eps) - sec.concrete(eps, false));
                    }
                    Point {
                        concrete: sec.concrete_nm(e, k, false),
                        force,
                    }
                })
                .collect()
        });
        Self { key, sides }
    }
    fn lookup(sec: Section, rows: &[(f64, f64)]) -> Rc<Self> {
        let mut key = Key([0.; 8 + ROWS]);
        key.0[..8].copy_from_slice(&[
            sec.h,
            sec.ab,
            sec.at,
            sec.rb,
            sec.eb,
            sec.rs,
            sec.rsc,
            rows.len() as f64,
        ]);
        for (z, r) in key.0[8..].iter_mut().zip(rows) {
            *z = r.1;
        }
        CACHE.with(|v| {
            let mut c = v.borrow_mut();
            if let Some(t) = c.iter().rev().find(|t| t.key == key) {
                return Rc::clone(t);
            }
            let t = Rc::new(Self::new(key, sec, rows));
            if c.len() >= 256 {
                c.clear();
            }
            c.push(t.clone());
            t
        })
    }
}
impl Point {
    #[inline]
    fn n(&self, rows: &[(f64, f64)]) -> f64 {
        let mut n = self.concrete[0];
        for (&f, &(a, _)) in self.force.iter().zip(rows) {
            n += f * a;
        }
        n
    }
    #[inline]
    fn m(&self, rows: &[(f64, f64)]) -> f64 {
        let mut m = self.concrete[1];
        for (&f, &(a, z)) in self.force.iter().zip(rows) {
            m -= f * a * z;
        }
        m
    }
}
// Return None for the small guard band near either boundary. Interpolation
// is a predictor and is never the independent verification.
fn screen(sec: Section, rows: &[(f64, f64)], nm: [f64; 2]) -> Option<bool> {
    if rows.len() > ROWS || rows.is_empty() {
        return None;
    }
    let c = Contour::lookup(sec, rows);
    let target = nm[0] * 1000.;
    let moment = nm[1] * 1e6;
    let nmin = c.sides[0][0].n(rows);
    let nmax = c.sides[0][3 * STEPS].n(rows);
    let guard = (nmax - nmin) * 0.0002;
    if target < nmin + guard || target > nmax - guard {
        return None;
    }
    for side in [usize::from(moment < 0.), usize::from(moment >= 0.)] {
        let p = &c.sides[side];
        let (mut l, mut r) = (0, 3 * STEPS);
        let (mut nl, mut nr) = (nmin, nmax);
        while r > l + 1 {
            let j = (l + r) / 2;
            let n = p[j].n(rows);
            if n < target {
                l = j;
                nl = n;
            } else {
                r = j;
                nr = n;
            }
        }
        if nr.partial_cmp(&nl) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        let ml = p[l].m(rows);
        let mr = p[r].m(rows);
        let limit = ml + (mr - ml) * ((target - nl) / (nr - nl));
        let margin = if side == 0 {
            limit - moment
        } else {
            moment - limit
        };
        let band = 0.005 * limit.abs() + 0.1 * (mr - ml).abs() + 1e3;
        if !margin.is_finite() || margin.abs() <= band {
            return None;
        }
        if margin < 0. {
            return Some(false);
        }
    }
    Some(true)
}
pub fn classify(sec: Section, rows: &[(f64, f64)], nm: [f64; 2]) -> Option<bool> {
    screen(sec, rows, nm)
}

// Compact analytical table for concrete in ULS. No grid interpolation
// of strains. Reuse each segment's geometry in the residual and tangent.
#[derive(Clone, Copy)]
pub(crate) struct Pieces {
    combined: bool,
    rb: f64,
    eb: f64,
    data: [[f64; 4]; 3],
}
thread_local! {static POLYS:RefCell<Vec<Pieces>>=const{RefCell::new(Vec::new())};}
impl Pieces {
    pub(crate) fn get(sec: Section) -> Self {
        POLYS.with(|q| {
            let mut list = q.borrow_mut();
            let combined = true;
            if let Some(t) = list
                .iter()
                .find(|t| t.combined == combined && t.rb == sec.rb && t.eb == sec.eb)
            {
                return *t;
            }
            let mut segments = crate::ndm::concrete_segments(sec.rb, sec.eb, sec.rt, false);
            let table = Self {
                combined,
                rb: sec.rb,
                eb: sec.eb,
                data: std::array::from_fn(|_| segments.next().unwrap()),
            };
            if list.len() >= 16 {
                list.clear();
            }
            list.push(table);
            table
        })
    }
    #[inline]
    pub(crate) fn eval(
        &self,
        sec: Section,
        e: f64,
        k: f64,
        rows: &[(f64, f64)],
    ) -> ([f64; 2], [f64; 3]) {
        if k == 0. {
            return (
                sec.row_nm(e, k, rows, false),
                sec.tangent(e, k, rows, false),
            );
        }
        let half = 0.5 * sec.h;
        let (mut n, mut m, mut i0, mut i1, mut i2) = (0., 0., 0., 0., 0.);
        for [left, right, a, b] in self.data {
            let za = (left - e) / k;
            let zb = (right - e) / k;
            let z1 = (-half).max(za.min(zb));
            let z2 = half.min(za.max(zb));
            if z2 <= z1 + 1e-12 {
                continue;
            }
            let s1 = a * (e + k * z1) + b;
            let s2 = a * (e + k * z2) + b;
            let w = 1000. * (z2 - z1);
            n += w * (s1 + s2) * 0.5;
            m -= w * ((2. * z1 + z2) * s1 + (z1 + 2. * z2) * s2) / 6.;
            let t = w * a;
            i0 += t;
            i1 += t * (z1 + z2) / 2.;
            i2 += t * (z1 * z1 + z1 * z2 + z2 * z2) / 3.;
        }
        for &(area, z) in rows {
            let x = e + k * z;
            let (stress, modulus) = if x >= 0. {
                (0., 0.)
            } else if x <= self.data[0][1] + 1e-12 {
                (-self.rb, 0.)
            } else if x <= self.data[1][1] + 1e-12 {
                (self.data[1][2] * x + self.data[1][3], self.data[1][2])
            } else {
                (self.eb * x, self.eb)
            };
            let force = 100. * area * (sec.steel(x) - stress);
            n += force;
            m -= force * z;
            let es = if x > -sec.rsc / 200000. && x < sec.rs / 200000. {
                200000.
            } else {
                0.
            };
            let t = 100. * area * (es - modulus);
            i0 += t;
            i1 += t * z;
            i2 += t * z * z;
        }
        ([n, m], [i0, i1, i2])
    }
}

// Local derivatives of both M(N) branches at fixed N for a trial section.
// Output M in kNm, dM/dN in m, dM/dA in kNm per cm², in strip bar order.
pub(crate) fn slopes(sec: Section, bars: &[(f64, f64)], n: f64) -> [(f64, f64, [f64; ROWS]); 2] {
    let c = Contour::lookup(sec, bars);
    std::array::from_fn(|side| {
        let p = &c.sides[side];
        let (mut l, mut r) = (0, p.len() - 1);
        let nt = n * 1e3;
        while r - l > 1 {
            let j = (r + l) / 2;
            if p[j].n(bars) < nt {
                l = j;
            } else {
                r = j;
            }
        }
        let a = p[l];
        let b = p[r];
        let na = a.n(bars);
        let delta = b.n(bars) - na;
        let u = if delta > 1e-6 {
            ((nt - na) / delta).clamp(0., 1.)
        } else {
            0.
        };
        let ma = a.m(bars);
        let dm = b.m(bars) - ma;
        let slope = if delta > 1e-6 { dm / delta } else { 0. };
        let mut g = [0.; ROWS];
        for (i, &(_, z)) in bars.iter().enumerate() {
            g[i] = (-z - slope) * (a.force[i] + u * (b.force[i] - a.force[i])) * 1e-6;
        }
        ((ma + u * dm) * 1e-6, slope / 1000., g)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn cases(mut run: impl FnMut(Section, &[(f64, f64)])) {
        for h in [500., 700., 1100.] {
            for rb in [22., 19.8] {
                for (ab, at) in [(56., 72.), (88., 44.)] {
                    let sec = Section {
                        h,
                        ab,
                        at,
                        rb,
                        eb: 36000.,
                        rt: 2.1,
                        rs: 435.,
                        rsc: 400.,
                    };
                    let rows = [
                        (34., ab - h / 2.),
                        (13., 158. - h / 2.),
                        (8., h / 2. - at),
                        (2., h / 2. - 128.),
                    ];
                    run(sec, &rows);
                }
            }
        }
    }
    fn close(x: f64, y: f64) {
        assert!((x - y).abs() <= 1e-10 * (1. + x.abs() + y.abs()), "{x} {y}");
    }
    #[test]
    fn tables_keep_displaced_concrete_and_each_row() {
        clear();
        cases(|s, rows| {
            let table = Contour::lookup(s, rows);
            for (p, sign) in table.sides.iter().zip([1., -1.]) {
                for (i, pt) in p.iter().enumerate() {
                    let (e, k) = plane(s, sign, i);
                    let [lo, hi] = s.bounds(k, false);
                    assert!((e - lo).abs().min((e - hi).abs()) < 1e-12);
                    let [n, m] = s.row_nm(e, k, rows, false);
                    close(pt.n(rows), n);
                    close(pt.m(rows), m);
                }
            }
            let mut r = rows.to_vec();
            r[0].0 *= 1.1;
            assert!(Rc::ptr_eq(&table, &Contour::lookup(s, &r)));
            r[1].1 += 2.;
            assert!(!Rc::ptr_eq(&table, &Contour::lookup(s, &r)));
        });
        CACHE.with(|c| assert_eq!(c.borrow().len(), 24));
    }
    #[test]
    fn joint_residual_and_tangent_match_reference() {
        cases(|s, rows| {
            let parts = Pieces::get(s);
            for k in (-100..=100).map(|j| j as f64 * 0.00024 / s.h) {
                let [lo, hi] = s.bounds(k, false);
                if lo > hi {
                    continue;
                }
                for e in [lo, 0.9 * lo + 0.1 * hi, (lo + hi) * 0.5, hi] {
                    let (f, t) = parts.eval(s, e, k, rows);
                    for (x, y) in f.into_iter().zip(s.row_nm(e, k, rows, false)) {
                        close(x, y);
                    }
                    for (x, y) in t.into_iter().zip(s.tangent(e, k, rows, false)) {
                        close(x, y);
                    }
                }
            }
        });
    }
    #[test]
    fn guard_reverts_to_reference_on_boundary() {
        cases(|s, rows| {
            for sign in [1., -1.] {
                for j in [32, 96, 142, 180, 254, 279] {
                    let (e, k) = plane(s, sign, j);
                    let [n, m] = s.row_nm(e, k, rows, false);
                    assert_eq!(screen(s, rows, [n / 1e3, m / 1e6]), None);
                }
            }
            assert_eq!(screen(s, rows, [0., 0.]), Some(true));
            assert_eq!(screen(s, rows, [0., 5000.]), Some(false));
        });
    }
}
