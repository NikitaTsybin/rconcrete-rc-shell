//! Sequential linear minimization of weighted layer areas. The local planes
//! guide trials only. They are never used as a certificate of capacity.
use super::*;
use crate::layered::{limit, solver, Stage, State};

pub(super) struct Cut {
    pub(super) normal: Vec<f64>, // required normal · A >= offset
    pub(super) offset: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

// Gradient of the strain constraint and signed violation at this state.
fn critical(s: &OrientedSection, q: State) -> Option<(State, f64)> {
    if let Some((theta, side)) = limit::governing(q.map(|v| v / (1. + 1e-9)), false) {
        let (a, b) = theta.sin_cos();
        let p = [-b * b, -a * a, -a * b];
        let face = |sign: f64| -> State {
            std::array::from_fn(|i| if i < 3 { p[i] } else { p[i - 3] * sign })
        };
        let u = face(side as f64);
        let v = face(-(side as f64));
        let e = dot(&q, &u);
        let other = dot(&q, &v);
        return Some(if other > 0. && e >= 2. {
            (
                std::array::from_fn(|i| (2. * e - 3.5) * u[i] + 1.5 * v[i]),
                e * (e - 3.5) + 1.5 * other,
            )
        } else {
            (u, e - 3.5)
        });
    }
    let (i, e) = (0..s.core.rows.len())
        .map(|i| (i, s.core.strain_at(i, q)))
        .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))?;
    let p = s.core.vector(i);
    let t = s.core.rows[i].t;
    Some((
        std::array::from_fn(|k| e.signum() * p[k % 3] * if k < 3 { 1. } else { t }),
        e.abs() - 25.,
    ))
}

impl GroupPlan {
    // At fixed lambda, J dq = (lambda F_A - R_A) dA. Solve one
    // transposed system irrespective of the number of linked groups.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn failure_plane(
        &self,
        x: &[f64],
        s: &OrientedSection,
        load: crate::Forces,
        long: bool,
        failed: State,
        ray: Option<(f64, State)>,
        wall_derivative: Option<(&[Layer], crate::Forces)>,
    ) -> Option<Cut> {
        let (grad, violation) = critical(s, failed)?;
        let (lambda, q) = ray.unwrap_or((1., failed));
        let st = if long {
            Stage::Sustained
        } else {
            Stage::Design
        };
        let jac = s.derivatives(q, st);
        let t: [[f64; 6]; 6] = std::array::from_fn(|i| std::array::from_fn(|j| jac.state[j][i]));
        let adj = solver::linear(t, grad)?;
        let effort = |f: crate::Forces| dot(&adj[..3], &f.n) + dot(&adj[3..], &f.m);
        let mut g = vec![0.; x.len()];
        let wall = wall_derivative.map(|(rows, df)| (rows, lambda * effort(df)));
        for (i, (j, col)) in self.active_rows(x).into_iter().zip(&jac.bars).enumerate() {
            let Some(j) = j else { continue };
            g[j] += dot(&adj, col);
            if let Some((physical, dm)) = wall {
                let r = &physical[i];
                {
                    g[j] -= dm
                        * super::wall_weight(r)
                        * 14000.
                        * ((self.shell.thickness_mm * 0.5 - r.cover_mm) * 0.001).powi(2);
                }
            }
        }
        let gap = if ray.is_some() {
            (1. - lambda) * effort(load)
        } else {
            violation
        };
        let scale = g.iter().fold(0_f64, |m, v| m.max(v.abs()));
        if !scale.is_finite() || scale < 1e-14 || !gap.is_finite() || gap <= 0. {
            return None;
        }
        for v in &mut g {
            *v /= scale;
        }
        let offset = dot(x, &g) + gap / scale + 0.00004;
        offset.is_finite().then_some(Cut { normal: g, offset })
    }

    pub(super) fn price(&self, a: &[f64]) -> f64 {
        self.groups
            .iter()
            .zip(a)
            .map(|(g, v)| g.layer_ids.len() as f64 * v)
            .sum()
    }
    pub(super) fn proposal(&self, x: &[f64], cuts: &[Cut]) -> Option<Vec<f64>> {
        let n = x.len();
        // Nonnegative decrease and increase variables. The current feasible
        // point is the initial slack basis, even for inconsistent local planes.
        let mut lp = Simplex::new(
            self.groups
                .iter()
                .map(|g| g.layer_ids.len() as f64)
                .collect(),
        );
        for (j, g) in self.groups.iter().enumerate() {
            lp.bound(j, x[j] - g.min_cm2);
            lp.bound(j + n, g.max_cm2 - x[j]);
        }
        for band in &self.bands {
            let mut u = vec![0.; n];
            for (&j, &w) in &band.weights {
                u[j] = w as f64;
            }
            lp.bound_row(&u, band.sum(x) - self.lower);
            for v in &mut u {
                *v = -*v;
            }
            lp.bound_row(&u, self.upper - band.sum(x));
        }
        for c in cuts {
            lp.bound_row(&c.normal, dot(x, &c.normal) - c.offset);
        }
        let d = lp.solve()?;
        let mut y = x.to_vec();
        for (j, g) in self.groups.iter().enumerate() {
            y[j] = (x[j] - d[j] + d[j + n]).clamp(g.min_cm2, g.max_cm2);
            if y[j] - g.min_cm2 < 1e-9 {
                y[j] = g.min_cm2;
            }
        }
        (self.price(&y) + 0.0001 < self.price(x)).then_some(y)
    }

    pub(super) fn joint(
        &self,
        x: &mut Vec<f64>,
        cuts: &std::cell::RefCell<Vec<Cut>>,
        building: &std::cell::Cell<bool>,
        test: &mut impl FnMut(&[f64]) -> bool,
        normalize_step: bool,
    ) {
        pr::bump(pr::Joint);
        let _t = pr::span(pr::JointNs);
        let mut accepted = false;
        let mut failures = 0;
        for _ in 0..(16 + 4 * x.len()) {
            let Some(mut a) = self.proposal(x, &cuts.borrow()) else {
                break;
            };
            if normalize_step {
                // Normalize the LP proposal only, six orders finer than
                // the 0.001 cm²/m coordinate search. Never quantize forces,
                // supplied areas, or the final equilibrium verification.
                let step = 1e-9;
                for (v, g) in a.iter_mut().zip(&self.groups) {
                    *v = ((*v / step).round() * step).clamp(g.min_cm2, g.max_cm2);
                }
            }
            let before = cuts.borrow().len();
            if test(&a) {
                *x = a;
                accepted = true;
                break;
            }
            failures += 1;
            if cuts.borrow().len() == before || failures >= 8 {
                // No reliable tangent, a repeated proposal or a long chain of
                // rejected layouts. Reduce the step towards a verified point.
                let mut hit = false;
                for _ in 0..10 {
                    for (v, w) in a.iter_mut().zip(x.iter()) {
                        *v = 0.5 * (*v + *w);
                    }
                    if self.price(&a) + 0.0001 >= self.price(x) {
                        break;
                    }
                    if test(&a) {
                        *x = a;
                        hit = true;
                        accepted = true;
                        failures = 0;
                        break;
                    }
                    if cuts.borrow().len() > before && failures < 8 {
                        hit = true;
                        break;
                    }
                }
                if !hit {
                    break;
                }
            }
        }
        // The coordinate pass consumes no further tangent planes.
        building.set(false);
        if !accepted {
            pr::bump(pr::JointFallback);
            self.refine(x, test);
            return;
        }
        // Check the nonlinear boundary per variable, using a local bracket
        // before expanding to a full coordinate search.
        for (j, g) in self.groups.iter().enumerate() {
            let mut ok = x[j];
            if ok - g.min_cm2 <= 0.001 {
                continue;
            }
            let mut slack = 0.001;
            let mut bad;
            loop {
                bad = (ok - slack).max(g.min_cm2);
                x[j] = bad;
                if !test(x) {
                    break;
                }
                ok = bad;
                if ok == g.min_cm2 {
                    break;
                }
                slack *= 8.;
            }
            while ok - bad > 0.001000001 {
                x[j] = 0.5 * (ok + bad);
                if test(x) {
                    ok = x[j];
                } else {
                    bad = x[j];
                }
            }
            x[j] = ok;
        }
    }
}

// Primal simplex in dictionary form. A pivot exchanges the non-basic
// decision/slack variable with the leaving basic variable. Bland tie breaks.
struct Simplex {
    rows: Vec<Vec<f64>>,
    rhs: Vec<f64>,
    obj: Vec<f64>,
    basic: Vec<usize>,
    free: Vec<usize>,
}
impl Simplex {
    fn new(cost: Vec<f64>) -> Self {
        let n = cost.len() * 2;
        Self {
            rows: vec![],
            rhs: vec![],
            obj: cost
                .iter()
                .copied()
                .chain(cost.iter().map(|x| -x))
                .collect(),
            basic: vec![],
            free: (0..n).collect(),
        }
    }
    fn bound(&mut self, j: usize, b: f64) {
        let mut u = vec![0.; self.free.len()];
        u[j] = 1.;
        self.add(u, b);
    }
    fn bound_row(&mut self, u: &[f64], b: f64) {
        self.add(u.iter().copied().chain(u.iter().map(|v| -v)).collect(), b)
    }
    fn add(&mut self, row: Vec<f64>, b: f64) {
        self.basic.push(self.free.len() + self.rows.len());
        self.rows.push(row);
        self.rhs.push(b.max(0.));
    }
    fn solve(mut self) -> Option<Vec<f64>> {
        for _ in 0..(16 * (self.basic.len() + self.free.len())) {
            let Some(j) = (0..self.free.len())
                .filter(|&j| self.obj[j] > 1e-9)
                .min_by_key(|&j| self.free[j])
            else {
                let mut x = vec![0.; self.free.len()];
                for (&k, &b) in self.basic.iter().zip(&self.rhs) {
                    if k < x.len() {
                        x[k] = b;
                    }
                }
                return x.iter().all(|v| v.is_finite()).then_some(x);
            };
            let r = (0..self.rows.len())
                .filter(|&i| self.rows[i][j] > 1e-10)
                .min_by(|&i, &k| {
                    (self.rhs[i] / self.rows[i][j])
                        .total_cmp(&(self.rhs[k] / self.rows[k][j]))
                        .then(self.basic[i].cmp(&self.basic[k]))
                })?;
            let pivot = self.rows[r][j];
            self.rows[r][j] = 1.;
            for v in &mut self.rows[r] {
                *v /= pivot;
            }
            self.rhs[r] /= pivot;
            let p = self.rows[r].clone();
            let b = self.rhs[r];
            for i in 0..self.rows.len() {
                if i == r {
                    continue;
                }
                let v = self.rows[i][j];
                self.rows[i][j] = 0.;
                for (a, d) in self.rows[i].iter_mut().zip(&p) {
                    *a -= v * d;
                }
                self.rhs[i] = (self.rhs[i] - v * b).max(0.);
            }
            let v = self.obj[j];
            self.obj[j] = 0.;
            for (a, d) in self.obj.iter_mut().zip(&p) {
                *a -= v * d;
            }
            std::mem::swap(&mut self.basic[r], &mut self.free[j]);
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn weighted_exchange_with_dependent_cuts() {
        // Spending one unit on the second variable allows removing
        // two three-row units. A duplicate constraint must not block pivoting.
        let mut lp = Simplex::new(vec![3., 1.]);
        for (i, b) in [5., 4., 3., 1.5].into_iter().enumerate() {
            lp.bound(i, b);
        }
        lp.bound_row(&[1., 2.], 0.);
        lp.bound_row(&[2., 4.], 0.);
        let d = lp.solve().unwrap();
        assert!((d[0] - d[2] - 3.).abs() < 1e-10);
        assert!((d[1] - d[3] + 1.5).abs() < 1e-10);
    }

    #[test]
    fn gradient_matches_equilibrium_with_oblique_and_split_rows() {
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
        rows[0].angle_deg = 31.;
        rows[3].angle_deg = 31.;
        let p = GroupPlan::new(&sh, &rows)
            .unwrap()
            .with_second_row(1, 8., 9, 92., 25.)
            .unwrap();
        let x = [14., 17.];
        let section = |a: &[f64]| OrientedSection::new(&sh, &p.layout(a).unwrap()).unwrap();
        let s = section(&x);
        let q = [-1.4, -1.3, 0.15, 2.4, 1.3, 0.07];
        let force = s.resultants(q, Stage::Design);
        let cut = p
            .failure_plane(&x, &s, force, false, q, None, None)
            .unwrap();
        let (g, _) = critical(&s, q).unwrap();
        let diff: Vec<_> = (0..x.len())
            .map(|i| {
                let f = |delta: f64| {
                    let mut a = x;
                    a[i] += delta;
                    let v = section(&a);
                    let sol = v
                        .core
                        .newton(
                            v.core.target(force).unwrap(),
                            v.core.material(Stage::Design),
                            q,
                        )
                        .unwrap();
                    dot(&g, &sol.q)
                };
                (f(-0.001) - f(0.001)) / 0.002
            })
            .collect();
        let scale = diff.iter().map(|x| x.abs()).fold(0., f64::max);
        for (a, b) in diff.iter().zip(&cut.normal) {
            assert!((a / scale - b).abs() < 1e-4, "{diff:?} {:?}", cut.normal);
        }
    }
}
