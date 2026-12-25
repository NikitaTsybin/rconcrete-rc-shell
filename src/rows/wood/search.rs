use super::*;
type V = [f64; 4];
fn dot(a: V, b: V) -> f64 {
    (0..4).map(|i| a[i] * b[i]).sum()
}
fn total(x: V) -> f64 {
    x.iter().sum()
}
fn add(a: V, t: f64, b: V) -> V {
    std::array::from_fn(|i| a[i] + t * b[i])
}
#[derive(Clone, Copy)]
struct Plane {
    g: V,
    r: f64,
}
// Minimize sum(x) above the four lower bounds subject to g.x >= r.
// Dual simplex tableau in column form. Each column has four coordinates
// and a reduced cost. Slack columns at optimum recover the primal areas.
fn minimum(cuts: &[Plane], lo: V) -> Option<V> {
    let mut cols: Vec<[f64; 5]> = (0..4)
        .map(|i| std::array::from_fn(|j| if i == j { 1. } else { 0. }))
        .collect();
    for &Plane { g, r } in cuts {
        cols.push([g[0], g[1], g[2], g[3], r - dot(g, lo)]);
    }
    let mut rhs = [1., 1., 1., 1., 0.];
    for _ in 0..96 {
        let mut best = 1e-8;
        let mut pick = 0;
        for (j, a) in cols.iter().enumerate() {
            if a[4] > best {
                best = a[4];
                pick = j;
            }
        }
        if best <= 1e-8 {
            return Some(std::array::from_fn(|i| lo[i] - cols[i][4]));
        }
        let col = cols[pick];
        let k = (0..4)
            .filter(|&i| col[i] > 1e-9)
            .min_by(|&i, &j| (rhs[i] / col[i]).total_cmp(&(rhs[j] / col[j])))?;
        for a in cols.iter_mut().chain(std::iter::once(&mut rhs)) {
            let u = a[k] / col[k];
            for i in 0..5 {
                a[i] -= col[i] * u;
            }
            a[k] = u;
        }
    }
    None
}
struct Model {
    cuts: Vec<Plane>,
    lo: V,
    hi: V,
    base: V,
}
impl Model {
    fn cut(&mut self, g: V, residual: f64, q: V) {
        let norm = g.iter().fold(0.0_f64, |z, v| z.max(v.abs()));
        if norm < 1e-9 || !norm.is_finite() || !residual.is_finite() {
            return;
        }
        let a = g.map(|v| v / norm);
        let r = (dot(a, q) - residual / norm).min(dot(a, self.base));
        let smallest: V = std::array::from_fn(|i| if a[i] > 0. { self.lo[i] } else { self.hi[i] });
        if dot(a, smallest) + 1e-9 < r {
            self.cuts.push(Plane { g: a, r });
        }
    }
}
// For a given strip form supporting planes at both moment limits and at
// the tension pole. At a row transition the next iteration relinearizes.
struct Strip {
    factors: ConcreteFactors,
    sec: ndm::Section,
    bars: Vec<(f64, f64)>,
    map: Vec<(usize, f64)>,
}
impl Strip {
    fn new(g: &Group, rows: &RowLayout, limits: &RowLayout, angle: f64) -> Self {
        let s = StripRows::new(rows, g.h, angle);
        let mut map = vec![];
        let mut bars = vec![];
        for (j, group) in rows.iter().enumerate() {
            let w = if j < 2 {
                angle.cos().powi(2)
            } else {
                angle.sin().powi(2)
            };
            if w < 1e-13 {
                continue;
            }
            let i = group.len() - 1;
            for (k, b) in group.iter().enumerate() {
                let z = (b.cover_mm - g.h / 2.) * if j % 2 == 0 { 1. } else { -1. };
                bars.push((w * b.area_cm2, z));
                map.push((j, if i == k { w } else { 0. }));
            }
        }
        debug_assert!(bars.len() <= crate::table::ROWS && limits.len() == 4);
        Self {
            factors: g.settings.concrete_factors,
            sec: s.section(g, false),
            bars,
            map,
        }
    }
    // Compute admissible excursion t from (n,m) along (dn,dm).
    fn excursion(
        &self,
        model: &mut Model,
        q: V,
        duration: Duration,
        [n, m]: [f64; 2],
        dn: f64,
        dm: f64,
    ) -> (f64, V) {
        let mut sec = self.sec;
        duration.apply(&mut sec, self.factors);
        let mut grad = [0.; 4];
        for &(j, w) in &self.map {
            grad[j] += 0.1 * sec.rs * w
        }
        let reserve = 0.1 * sec.rs * self.bars.iter().map(|b| b.0).sum::<f64>() - n;
        model.cut(grad, reserve, q);
        let mut best = if dn > 1e-9 { reserve / dn } else { 1e8 };
        let mut normal = if dn > 1e-9 {
            grad.map(|x| x / dn)
        } else {
            [0.; 4]
        };
        let mut t = 0.;
        for k in 0..4 {
            let mut next = if dn > 1e-9 { reserve / dn } else { 1e8 };
            let mut tangent = if dn > 1e-9 {
                grad.map(|x| x / dn)
            } else {
                [0.; 4]
            };
            for (side, (limit, slope, d)) in crate::table::slopes(sec, &self.bars, n + t * dn)
                .into_iter()
                .enumerate()
            {
                let sign = if side == 0 { 1. } else { -1. };
                let mut g = [0.; 4];
                for (l, &(j, w)) in self.map.iter().enumerate() {
                    g[j] += sign * d[l] * w;
                }
                let rem = sign * (limit - m - t * dm);
                if k == 0 {
                    model.cut(g, rem, q);
                }
                let rate = sign * (dm - slope * dn);
                if rate > 1e-8 && t + rem / rate < next {
                    next = t + rem / rate;
                    tangent = g.map(|x| x / rate);
                }
            }
            best = next;
            normal = tangent;
            if next <= 0. || next > 32. || (next - t).abs() < 0.0001 || dn.abs() < 1e-8 {
                break;
            }
            t = next;
        }
        (best, normal)
    }
}
fn linearize(
    model: &mut Model,
    g: &Group,
    limits: &RowLayout,
    data: &[State],
    active: &[Cut],
    rows: &RowLayout,
    q: V,
) {
    let axes = [0., std::f64::consts::FRAC_PI_2].map(|a| Strip::new(g, rows, limits, a));
    for s in data {
        let f = s.f;
        for sign in [1., -1.] {
            let [(x, gx), (y, gy)] = std::array::from_fn(|j| {
                axes[j].excursion(
                    model,
                    q,
                    s.duration,
                    [f.n[j], f.m[j]],
                    sign * f.n[2],
                    sign * f.m[2],
                )
            });
            // Wood K requires K <= x and 1/K <= y. Linearize the boundary
            // of the positive region x*y >= 1 in the two scalar excursions.
            if x > 0. && y > 0. && x * y < 4. {
                let a = (y / x).sqrt();
                model.cut(add(gx.map(|v| a * v), 1. / a, gy), a * x + y / a - 2., q);
            }
            if f.n[2] == 0. && f.m[2] == 0. {
                break;
            }
        }
    }
    for &cut in active {
        if let Cut::Local(i, j) = cut {
            let s = data[i];
            let a = (j as f64).to_radians();
            Strip::new(g, rows, limits, a).excursion(model, q, s.duration, s.f.angle(a), 0., 0.);
        }
    }
}
fn areas(rows: &RowLayout) -> V {
    std::array::from_fn(|j| rows[j].iter().map(|b| b.area_cm2).sum())
}
pub(super) fn improve(
    check: &mut Checks,
    limits: &RowLayout,
    lower: Units,
    cap: Units,
    seed: Units,
    make: impl Fn(Units) -> RowLayout,
    radii: &[f64],
) -> Units {
    if seed == lower {
        return seed;
    }
    let mut best = seed;
    for &radius in radii {
        let seed = best;
        let base = areas(&make(seed));
        let next = attempt(check, limits, lower, cap, seed, &make, radius);
        if total(areas(&make(next))) < total(base) - 0.0099 {
            best = next;
        }
    }
    best
}
fn attempt(
    check: &mut Checks,
    limits: &RowLayout,
    lower: Units,
    cap: Units,
    seed: Units,
    make: &impl Fn(Units) -> RowLayout,
    radius: f64,
) -> Units {
    let base = areas(&make(seed));
    let lo = areas(&make(lower));
    let floor = lo;
    if total(base) - total(lo) < ROUNDING_WINDOW {
        return seed;
    }
    let hi = std::array::from_fn(|j| (cap[j] as f64 / 100.).min(total(base) - total(lo) + lo[j]));
    let (lo, hi) = if radius > 0. {
        (
            std::array::from_fn(|j| lo[j].max(base[j] - radius)),
            std::array::from_fn(|j| hi[j].min(base[j] + radius)),
        )
    } else {
        (lo, hi)
    };
    let mut model = Model {
        lo,
        hi,
        base,
        cuts: Vec::new(),
    };
    for j in 0..4 {
        let mut g = [0.; 4];
        g[j] = -1.;
        model.cuts.push(Plane { g, r: -hi[j] });
    }
    let mut best = seed;
    let mut cost = total(base);
    let mut q = base;
    let mut trial = make(seed);
    let mut seen = vec![seed];
    for iter in 0..9 {
        // A diagonal can project every active row. Keep the feasible
        // candidate if it no longer fits the fixed-size derivative table.
        if trial.iter().map(Vec::len).sum::<usize>() > crate::table::ROWS {
            break;
        }
        // Freeze My only within this linearization, then recompute wall
        // stiffness and all moments for every proposed layout before acceptance.
        let adjusted;
        let states = if check.g.wall.is_some() {
            let Ok((cases, _)) = actions(check.g, check.cases, &trial) else {
                break;
            };
            adjusted = wall_states(&cases);
            if adjusted.len() != check.data.len() {
                break;
            }
            &adjusted[..]
        } else {
            check.data
        };
        linearize(
            &mut model,
            check.g,
            limits,
            states,
            &check.active,
            &trial,
            q,
        );
        let Some(goal) = minimum(&model.cuts, lo) else {
            break;
        };
        if !goal.iter().all(|v| v.is_finite()) || total(goal) >= cost - 0.0099 {
            break;
        }
        let mut candidate = [0; 4];
        let mut actual = [0.; 4];
        let mut found = false;
        for slack in [0., 0.011, 0.03, 0.08, 0.2, 0.5, 1.0] {
            candidate = std::array::from_fn(|j| {
                if goal[j] <= floor[j] + 1e-7 {
                    lower[j]
                } else {
                    (((goal[j] + slack) * 100. - 1e-7).ceil() as u32).clamp(lower[j], cap[j])
                }
            });
            if seen.contains(&candidate) {
                continue;
            }
            trial = make(candidate);
            actual = areas(&trial);
            if total(actual) >= cost - 0.0099 {
                break;
            }
            found = true;
            break;
        }
        if !found {
            break;
        }
        seen.push(candidate);
        q = actual;
        let passed = check.trial_rows(&trial);

        if passed {
            cost = total(q);
            best = candidate;
            if cost - total(goal) < ROUNDING_WINDOW || iter >= 3 {
                break;
            }
        }
    }
    // A tangent model can approach a feasible corner from outside at every
    // iteration. Before reverting to the seed, try small upward steps on the
    // free variables, leaving the background rows at their exact floor.
    if best == seed && seen.len() > 1 {
        let last = *seen.last().unwrap();
        for step in [1, 2, 4, 8, 16, 32, 64, 128] {
            let bumped = std::array::from_fn(|j| {
                if last[j] == lower[j] {
                    lower[j]
                } else {
                    last[j].saturating_add(step).min(cap[j])
                }
            });
            let rows = make(bumped);
            if total(areas(&rows)) >= cost - 0.0099 {
                break;
            }
            if check.trial_rows(&rows) {
                return bumped;
            }
        }
        // If a bound itself is active, retreat towards the original
        // feasible design. Never rely on convexity for acceptance.
        for weight in [1u64, 4, 16, 64, 128, 256, 512] {
            let mixed = std::array::from_fn(|j| {
                ((last[j] as u64 * (1024 - weight) + seed[j] as u64 * weight).div_ceil(1024) as u32)
                    .clamp(lower[j], cap[j])
            });
            let rows = make(mixed);
            if total(areas(&rows)) < cost - 0.0099 && check.trial_rows(&rows) {
                return mixed;
            }
        }
    }
    best
}
#[test]
fn coupled_minimum_and_box() {
    let v = minimum(
        &[
            Plane {
                g: [1., 2., 0., 0.],
                r: 12.,
            },
            Plane {
                g: [0., -1., 0., 0.],
                r: -3.,
            },
            Plane {
                g: [0., 0., 1., 1.],
                r: 6.,
            },
        ],
        [1.; 4],
    )
    .unwrap();
    assert!((total(v) - 15.).abs() < 1e-6 && (v[1] - 3.).abs() < 1e-6);
}
