//! Directional derivative at a fixed controlling normal, on the current
//! crack, tension-set and spacing branches. Only used for trial proposals.
use super::super::{direction, Direction};
use super::{Cases, Demand, Face, GroupPlan, GroupService, Layer, OrientedSection, Shell};
use crate::layered::{solver, Load, Service, Stage, State};

struct Point<'a> {
    section: &'a OrientedSection,
    active: Vec<Option<usize>>,
    n: usize,
}
fn proj(q: State, p: [f64; 3]) -> (f64, f64) {
    let h = |i: usize| q[i] * p[0] + q[i + 1] * p[1] + q[i + 2] * p[2];
    (h(0), h(3))
}
impl Point<'_> {
    fn partials(&self, q: State, stage: Stage, goal: State) -> Option<(Vec<State>, State)> {
        let d = self.section.derivatives(q, stage);
        let mut a = vec![[0.; 6]; self.n];
        for (j, b) in self.active.iter().zip(d.bars) {
            if let Some(j) = j {
                for (v, f) in a[*j].iter_mut().zip(b) {
                    *v -= f;
                }
            }
        }
        for r in &mut a {
            *r = solver::linear(d.state, *r)?;
        }
        Some((a, solver::linear(d.state, goal)?))
    }
    fn gradient(
        &self,
        service: &Service<Layer>,
        loads: [Load; 2],
        dir: Direction,
        short: bool,
    ) -> Option<Vec<f64>> {
        let p = direction(dir.angle_deg);
        let h = self.section.core.h;
        let material = self.section.core.material(Stage::Before);
        let transition = 600. * material.rbt / material.eb;
        let sign = if dir.face == Face::MinusZ { -1. } else { 1. };
        let t = sign * (1. - 2. * dir.cover_mm / h);
        let mut grad = vec![0.; self.n];
        for (idx, load) in loads.into_iter().enumerate() {
            let (factor, c, app, w) = if idx == 0 {
                (
                    if short { 1. } else { 0. },
                    service.crack_full.as_ref(),
                    service.full.q,
                    dir.full,
                )
            } else {
                (
                    if short { 0.4 } else { 1.4 },
                    service.crack_sustained.as_ref(),
                    service.sustained.q,
                    dir.sustained,
                )
            };
            if factor == 0. || w.width_mm <= 0. {
                continue;
            }
            let c = c?;
            let goal = std::array::from_fn(|i| {
                if c.path == crate::CrackPath::FixedN && (i < 3) != c.axial_only {
                    0.
                } else if i < 3 {
                    load.n[i]
                } else {
                    load.m[i - 3]
                }
            });
            let (mut pre, db) = self.partials(c.before.q, Stage::Before, goal)?;
            let (mut post, da) = self.partials(c.after.q, Stage::Cracked, goal)?;
            let (applied, _) = self.partials(app, Stage::Cracked, [0.; 6])?;
            let (s, u) = c.angle_rad.sin_cos();
            let onset = |q, side: f64| {
                let (e, b) = proj(q, [u * u, s * s, s * u]);
                e + b * side * c.face as f64
            };
            let g = |q| {
                if onset(c.before.q, -1.) > 0. {
                    (2. * onset(c.before.q, 1.) - 0.15) * onset(q, 1.) + 0.05 * onset(q, -1.)
                } else {
                    onset(q, 1.)
                }
            };
            if g(db).abs() < 1e-12 {
                return None;
            }
            let mut total = 0.;
            let mut per = 0.;
            let mut diff = vec![[0.; 3]; self.n];
            for (i, (r, j)) in service.rows.iter().zip(&self.active).enumerate() {
                if r.row.face != dir.face {
                    continue;
                }
                let [a, b, z] = self.section.core.vector(i);
                let weight = a * p[0] + b * p[1] + 2. * z * p[2];
                total += weight * r.row.area_cm2;
                let tensile = if idx == 0 {
                    r.full.sigma > 0.
                } else {
                    r.sustained.sigma > 0.
                };
                if tensile {
                    per += weight * r.row.area_cm2 / r.row.diameter_mm;
                }
                if let Some(j) = j {
                    diff[*j][0] += weight * (r.row.cover_mm - dir.cover_mm);
                    if tensile {
                        diff[*j][1] += weight;
                        diff[*j][2] += weight / r.row.diameter_mm;
                    }
                }
            }
            if total <= 1e-12 {
                return None;
            }
            let (v, k) = proj(c.before.q, p);
            let (mid, bend) = proj(app, p);
            let (_, bc) = proj(c.after.q, p);
            let opposite = mid - bend.abs();
            for j in 0..self.n {
                let dl = -g(pre[j]) / g(db);
                for i in 0..6 {
                    pre[j][i] += dl * db[i];
                    post[j][i] += dl * da[i];
                }
                let [moment, darea, dper] = diff[j];
                let dc = moment / total;
                let dt = -sign * 2. * dc / h;
                let (dm, dk) = proj(applied[j], p);
                let (dm0, dk0) = proj(post[j], p);
                let de = dm + t * dk + bend * dt;
                let de0 = dm0 + t * dk0 + bc * dt;
                let deff = if w.psi > 0.2 && w.psi < 1. {
                    de - 0.8 * de0
                } else {
                    w.psi * de
                };
                let dphi = if opposite < 0. && opposite > -transition {
                    0.2 * (dm - bend.signum() * dk) / transition
                } else {
                    0.
                };
                let area = w.tension_cm2;
                let ds = if area > 1e-12 && per > 0. {
                    let d = crate::equivalent_diameter(area, per);
                    let dd = (darea - d * dper) / per;
                    let (dv, dbend) = proj(pre[j], p);
                    let (xt, dx) = if v + k.abs() <= 0. {
                        (0., 0.)
                    } else if v >= k.abs() {
                        (h, 0.)
                    } else {
                        (
                            0.5 * h * (1. + v / k.abs()),
                            0.5 * h * (dv - v * dbend / k) / k.abs(),
                        )
                    };
                    let ht = xt.max(2. * dir.cover_mm).min(0.5 * h);
                    let dh = if ht >= 0.5 * h {
                        0.
                    } else if xt <= 2. * dir.cover_mm {
                        2. * dc
                    } else {
                        dx
                    };
                    let raw = 5. * ht * d / area;
                    if raw <= (10. * d).max(100.) {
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
                        raw * (dh / ht + dd / d - darea / area)
                    }
                } else {
                    0.
                };
                grad[j] += factor
                    * 0.0005
                    * (w.spacing_mm * (dphi * w.effective_permille + w.phi3 * deff)
                        + ds * w.phi3 * w.effective_permille);
            }
        }
        grad.iter().all(|v| v.is_finite()).then_some(grad)
    }
}

use super::joint::Cut;
impl GroupPlan {
    fn sls_planes(&self, cases: &Cases, x: &[f64], trial: bool) -> Option<(Vec<Cut>, bool)> {
        let section = OrientedSection::new(
            &Shell {
                second_order: true,
                ..self.shell
            },
            &self.analysis_rows(x).ok()?,
        )
        .ok()?;
        let point = Point {
            section: &section,
            active: self.active_rows(x),
            n: x.len(),
        };
        let mut cuts = Vec::new();
        let mut pass = true;
        let mut limit = |normal: Vec<f64>, gap: f64| {
            let offset = normal.iter().zip(x).map(|(a, b)| a * b).sum::<f64>()
                - if trial { gap } else { gap.max(0.) };
            cuts.push(Cut { normal, offset });
        };
        for c in &cases.raw {
            let loads = [c.norm[0], c.long[0]];
            if loads.iter().all(|l| l.n == [0.; 3] && l.m == [0.; 3]) {
                continue;
            }
            let (response, search) = section.normal_search(loads[0], loads[1]).ok()?;
            let a = if self.spacing_400 {
                search.search_with_spacing_400(180)
            } else {
                search.search(180)
            }
            .ok()?;
            pass &= a.passed();
            for (short, dir, w, max) in [
                (false, a.long, a.long.long_mm, self.shell.settings.acrcl),
                (true, a.short, a.short.short_mm, self.shell.settings.acrcsh),
            ] {
                if w < 0.82 * max {
                    continue;
                }
                let mut n = point.gradient(&response, loads, dir, short)?;
                let size = n.iter().map(|v| v.abs()).fold(0., f64::max);
                if size < 1e-10 {
                    return None;
                }
                for v in &mut n {
                    *v /= -size;
                }
                limit(n, (max - w - if trial { 2e-6 } else { 0. }) / size);
            }
        }
        (trial || !cuts.is_empty()).then_some((cuts, pass))
    }

    /// Эксперимент. Улучшаем только уже подтверждённую раскладку.
    /// При неудаче остаётся исходная проверенная площадь.
    pub fn add_service_joint(&self, d: &[Demand], lo: &[f64]) -> Result<GroupService, String> {
        let mut best = self.add_service_refined(d, lo)?;
        if best.initial.passed() {
            return Ok(best);
        }
        let cases = Cases::new(self, d)?;
        let mut sweep = super::service::Envelope {
            plan: self,
            cases: &cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        };
        for _ in 0..3 {
            let x = &best.areas;
            let Some((mut cuts, _)) = self.sls_planes(&cases, x, false) else {
                break;
            };
            for j in 0..x.len() {
                let mut n = vec![0.; x.len()];
                n[j] = 1.;
                let step = 0.07 * x[j];
                cuts.push(Cut {
                    normal: n.clone(),
                    offset: lo[j].max(x[j] - step),
                });
                n[j] = -1.;
                cuts.push(Cut {
                    normal: n,
                    offset: -(x[j] + step),
                });
            }
            let Some(next) = self.proposal(x, &cuts) else {
                break;
            };
            let mut accept = None;
            for k in 0..7 {
                let y: Vec<_> = x
                    .iter()
                    .zip(&next)
                    .zip(lo)
                    .map(|((&a, &b), &l)| (a + (b - a) * 0.5_f64.powi(k)).max(l))
                    .collect();
                if self.price(&y) + 0.001 >= self.price(x) {
                    break;
                }
                if !sweep.acceptable(&y) {
                    continue;
                }
                let Ok(v) = sweep.evaluate(&y, 1800, false) else {
                    continue;
                };
                if v.passed() && cases.check(self, &y).is_ok() {
                    accept = Some((y, v));
                    break;
                }
            }
            let Some((y, v)) = accept else {
                break;
            };
            best.areas = y;
            best.verified = v;
        }
        best.attempts += sweep.attempts;
        Ok(best)
    }
}

impl GroupPlan {
    // Cutting planes from rejected layouts are local search hints.
    // The LP is always based at the original coarse layout so later
    // proposals can reverse a previous move or switch the governing face.
    pub(super) fn active_sls(
        &self,
        sweep: &mut super::service::Envelope<'_>,
        lo: &[f64],
        anchor: &[f64],
        initial: &super::ServiceCheck,
    ) -> Option<GroupService> {
        let mut cuts = Vec::new();
        for j in 0..lo.len() {
            let mut n = vec![0.; lo.len()];
            n[j] = 1.;
            cuts.push(Cut {
                normal: n.clone(),
                offset: lo[j],
            });
            n[j] = -1.;
            cuts.push(Cut {
                normal: n,
                offset: -1.35 * anchor[j],
            });
        }
        let mut y = anchor.to_vec();
        let mut checked: Option<GroupService> = None;
        let mut previous = f64::INFINITY;
        for k in 0..12 {
            let Some((planes, pass)) = self.sls_planes(sweep.cases, &y, true) else {
                break;
            };
            let cost = self.price(&y);
            cuts.extend(planes);
            if k > 0
                && pass
                && checked
                    .as_ref()
                    .is_none_or(|a| cost + 0.001 < self.price(&a.areas))
            {
                let Ok(v) = sweep.evaluate(&y, 1800, false) else {
                    break;
                };
                if !v.passed() {
                    break;
                }
                let more = std::cell::RefCell::new(Vec::new());
                if sweep
                    .cases
                    .check_first(self, &y, &mut 0, None, super::Transport::Cold, Some(&more))
                    .is_ok()
                {
                    checked = Some(GroupService {
                        areas: y.clone(),
                        initial: initial.clone(),
                        verified: v,
                        attempts: sweep.attempts,
                        reserve: false,
                    });
                } else if more.borrow().is_empty() {
                    break;
                } else {
                    cuts.extend(more.into_inner());
                }
            }
            let Some(mut z) = self.proposal(anchor, &cuts) else {
                break;
            };
            for (p, l) in z.iter_mut().zip(lo) {
                *p = p.max(*l);
            }
            let next = self.price(&z);
            if checked
                .as_ref()
                .is_some_and(|a| next + 0.001 >= self.price(&a.areas))
            {
                break;
            }
            if (previous - next).abs() < 1e-8 && z.iter().zip(&y).all(|(a, b)| (a - b).abs() < 1e-7)
            {
                break;
            }
            previous = next;
            y = z;
        }
        if let Some(v) = &mut checked {
            v.attempts = sweep.attempts;
        }
        checked
    }
}

// Minimum of a regularized physical area on linearized constraints.
// Weighted projection by cyclic dual coordinate descent. The estimate
// is only a trial point, never a feasibility certificate.
impl GroupPlan {
    fn balanced_trial(&self, x: &[f64], lo: &[f64], planes: &[Cut]) -> Option<Vec<f64>> {
        let w: Vec<_> = self
            .groups
            .iter()
            .map(|g| g.layer_ids.len() as f64)
            .collect();
        let mean = self.price(x) / w.iter().sum::<f64>();
        let upper: Vec<_> = self
            .groups
            .iter()
            .zip(x)
            .map(|(g, a)| g.max_cm2.min(a + 0.35 * mean))
            .collect();
        let mut y = vec![-2. * mean; x.len()];
        let norm: Vec<f64> = planes
            .iter()
            .map(|p| p.normal.iter().zip(&w).map(|(g, a)| g * g / a).sum())
            .collect();
        let mut dual = vec![0.; planes.len()];
        let mut box_shift = vec![0.; x.len()];
        for _ in 0..192 {
            let old = y.clone();
            for ((p, m), lambda) in planes.iter().zip(&norm).zip(&mut dual) {
                if *m <= 1e-14 {
                    continue;
                }
                let residual = p.offset - p.normal.iter().zip(&y).map(|(g, a)| g * a).sum::<f64>();
                let step = (residual / m).max(-*lambda);
                *lambda += step;
                for ((a, g), wi) in y.iter_mut().zip(&p.normal).zip(&w) {
                    *a += step * g / wi;
                }
            }
            for j in 0..y.len() {
                let a = y[j] + box_shift[j];
                y[j] = a.clamp(lo[j], upper[j]);
                box_shift[j] = a - y[j];
            }
            if old.iter().zip(&y).all(|(a, b)| (a - b).abs() < 1e-9) {
                break;
            }
        }
        self.layout(&y).ok()?;
        Some(y)
    }

    /// Keep a verified incumbent. Update the trial constraints even if
    /// the first step fails. No change of the minimum areas from ULS.
    pub fn add_service_balanced(&self, d: &[Demand], lo: &[f64]) -> Result<GroupService, String> {
        let mut best = self.add_service_refined(d, lo)?;
        if best.initial.passed() || self.price(&best.areas) - self.price(lo) < 0.05 {
            return Ok(best);
        }
        let start = best.areas.clone();
        let cases = Cases::new(self, d)?;
        let mut sweep = super::service::Envelope {
            plan: self,
            cases: &cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        };
        let mut y = start.clone();
        let mut cuts = Vec::new();
        for k in 0..8 {
            let Some((planes, pass)) = self.sls_planes(&cases, &y, true) else {
                break;
            };
            cuts.extend(planes);
            if k > 0 && pass {
                let Ok(v) = sweep.evaluate(&y, 1800, false) else {
                    break;
                };
                if !v.passed() {
                    break;
                }
                let more = std::cell::RefCell::new(Vec::new());
                if cases
                    .check_first(self, &y, &mut 0, None, super::Transport::Cold, Some(&more))
                    .is_ok()
                {
                    best.areas = y;
                    best.verified = v;
                    break;
                }
                if more.borrow().is_empty() {
                    break;
                }
                cuts.extend(more.into_inner());
            }
            let Some(z) = self.balanced_trial(&start, lo, &cuts) else {
                break;
            };
            if self.price(&z) + 0.001 >= self.price(&start)
                || z.iter().zip(&y).all(|(a, b)| (a - b).abs() < 1e-7)
            {
                break;
            }
            y = z;
        }
        best.attempts += sweep.attempts;
        Ok(best)
    }
}

// Sequential linear minimization in a box around a verified service layout.
// A trial may move several groups at once. The planes are search hints only.
impl GroupPlan {
    pub(super) fn polish_service(&self, cases: &Cases, lo: &[f64], best: &mut GroupService) {
        let mut x = best.areas.clone();
        // Keep the verified face distribution when reallocation only
        // trades nearly equal costs. This threshold affects search only.
        let goal = 0.98 * self.price(&x);
        let mut sweep = super::service::Envelope {
            plan: self,
            cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        };
        let mut cuts = Vec::new();
        let mut radius = 0.12;
        let mut accepted = 0;
        for _ in 0..32 {
            let Some((planes, pass)) = self.sls_planes(cases, &x, true) else {
                break;
            };
            if planes.is_empty() {
                break;
            }
            sweep.attempts += 1;
            cuts.extend(planes);
            let gain = self.price(&best.areas) - self.price(&x);
            if pass && gain > 0.001 && self.price(&x) <= goal {
                if let Ok(v) = sweep.evaluate(&x, 1800, false) {
                    if v.passed() && cases.check(self, &x).is_ok() {
                        best.areas = x.clone();
                        best.verified = v;
                        accepted += 1;
                        if accepted >= 9 || gain < 0.000001 * self.price(&x) {
                            break;
                        }
                    }
                }
            }
            let n = cuts.len();
            for (j, &a) in best.areas.iter().enumerate() {
                let mut normal = vec![0.; lo.len()];
                normal[j] = 1.;
                cuts.push(Cut {
                    normal: normal.clone(),
                    offset: lo[j].max(a * (1. - radius)),
                });
                normal[j] = -1.;
                cuts.push(Cut {
                    normal,
                    offset: -a * (1. + radius),
                });
            }
            let next = self.proposal(&best.areas, &cuts);
            cuts.truncate(n);
            let Some(mut z) = next else {
                break;
            };
            for (i, u) in z.iter_mut().enumerate() {
                *u = ((*u * 1e8).round() * 1e-8).clamp(lo[i], self.groups[i].max_cm2);
            }
            // Stop early if even the current linearized search cannot
            // offer a material improvement inside the trust region.
            if self.price(&z) > goal || self.price(&z) + 0.001 >= self.price(&best.areas) {
                break;
            }
            if x.iter().zip(&z).all(|(a, b)| (a - b).abs() < 1e-6) {
                radius *= 0.5;
                if radius < 0.005 {
                    break;
                }
            }
            x = z;
        }
        best.attempts += sweep.attempts;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sls_tangents_match_fixed_normal_differences() {
        let sh = Shell::plate(
            300.,
            crate::Settings {
                concrete: 5,
                steel: 0,
                ..Default::default()
            },
        );
        let mut rows: Vec<Layer> =
            serde_json::from_str(include_str!("../../../../examples/grouped_wall.json")).unwrap();
        for r in &mut rows {
            r.angle_deg += 17.;
        }
        let p = GroupPlan::new(&sh, &rows).unwrap();
        let x = [16., 19.];
        let section = |v: &[f64]| OrientedSection::new(&sh, &p.layout(v).unwrap()).unwrap();
        let s = section(&x);
        let point = Point {
            section: &s,
            active: p.active_rows(&x),
            n: 2,
        };
        let loads = [
            Load {
                n: [35., 22., 11.],
                m: [88., 57., 15.],
            },
            Load {
                n: [22., 10., 7.],
                m: [70., 44., 11.],
            },
        ];
        let calc = |v: &[f64]| section(v).normal_search(loads[0], loads[1]).unwrap();
        let (r, search) = calc(&x);
        let face = search.search(180).unwrap().long.face;
        let width = |v: &[f64]| calc(v).1.along(face, 31.).unwrap().0;
        let dir = width(&x);
        assert!(dir.long_mm > 0. && dir.short_mm > 0.);
        for short in [false, true] {
            let grad = point.gradient(&r, loads, dir, short).unwrap();
            let get = |v: &[f64]| {
                let d = width(v);
                if short {
                    d.short_mm
                } else {
                    d.long_mm
                }
            };
            for j in 0..2 {
                let mut a = x;
                let mut b = x;
                a[j] -= 1e-3;
                b[j] += 1e-3;
                let fd = (get(&b) - get(&a)) / 0.002;
                assert!(
                    (grad[j] - fd).abs() < 2e-6 * fd.abs() + 1e-8,
                    "group {j}, short={short} analytic={} fd={fd}",
                    grad[j]
                );
            }
        }
    }
}
