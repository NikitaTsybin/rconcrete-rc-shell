//! Касательная по углу полосы. Все производные по радианам.
use super::*;

thread_local! {
    static EARLY:std::cell::Cell<Option<bool>>=const {std::cell::Cell::new(None)};
}

impl Shell {
    pub(crate) fn selection_scope(&self, method: DesignMethod) -> impl Drop {
        struct Reset(Option<bool>);
        impl Drop for Reset {
            fn drop(&mut self) {
                EARLY.set(self.0)
            }
        }
        let saved = EARLY.get();
        if saved.is_none() {
            EARLY.set(Some(match method {
                DesignMethod::Combined => true,
                DesignMethod::Angular => self.wall.is_none(),
                _ => false,
            }));
        }
        Reset(saved)
    }
    /// Только для внешней проверки результата по прочности.
    pub fn dense_check(&self, d: &[Demand], r: &RowLayout) -> Result<Option<Direction>, String> {
        let (g, raw) = prepare(self, r, d)?;
        let (cases, _) = actions(&g, &raw, r)?;
        let angles: Vec<_> = (0..1800).map(|i| (i as f64 / 10.).to_radians()).collect();
        Ok(strength(&g, &cases, r, &angles))
    }
}
#[derive(Clone, Copy, Debug)]
struct Point {
    angle: f64,
    score: f64,
    slope: f64,
    branch: usize,
}
fn force_rate(f: [f64; 3], s2: f64, c2: f64) -> f64 {
    (f[1] - f[0]) * s2 + 2. * f[2] * c2
}

// Одно решение НДМ. Производные e и k получаем из уже известной точки.
fn point(g: &Group, rows: &RowLayout, s: State, a: f64) -> Result<Option<Point>, Direction> {
    let angle = a.rem_euclid(std::f64::consts::PI);
    let strip = StripRows::new(rows, g.h, angle, g.settings.diameter_mm);
    let mut sec = strip.section(g, false);
    s.duration.apply(&mut sec, g.settings.concrete_factors);
    let st = sec
        .row_equilibrium(s.f.angle(angle), &strip.bars, false, None)
        .ok_or(Direction {
            combination: s.id,
            angle_rad: angle,
        })?;
    Ok(gradient(g, rows, s, angle, &strip, sec, st))
}
fn gradient(
    g: &Group,
    rows: &RowLayout,
    s: State,
    angle: f64,
    strip: &StripRows,
    sec: ndm::Section,
    st: ndm::State,
) -> Option<Point> {
    let score = strain_score(st, g.h, &strip.bars)?;
    let (s2, c2) = (2. * angle).sin_cos();
    if s2.abs() < 1e-8 || st.residual > 1e-8 {
        return None;
    }
    let [i0, i1, i2] = sec.tangent(st.e, st.k, &strip.bars, false);
    let det = i0 * i2 - i1 * i1;
    if !det.is_finite() || det <= 1e-10 * (i0 * i2).abs() {
        return None;
    }
    let mut dn = force_rate(s.f.n, s2, c2) * 1000.;
    let mut dm = force_rate(s.f.m, s2, c2) * 1e6;
    for (j, group) in rows.iter().enumerate() {
        let dw = if j < 2 { -s2 } else { s2 };
        for r in group {
            let z = (r.cover_mm - 0.5 * g.h) * if j % 2 == 0 { 1. } else { -1. };
            let e = st.e + st.k * z;
            let df = 100. * r.area_cm2 * dw * (sec.steel(e) - sec.concrete(e, false));
            dn -= df;
            dm += df * z;
        }
    }
    let de = (i2 * dn + i1 * dm) / det;
    let dk = (-i1 * dn - i0 * dm) / det;
    let t = st.k.abs() * g.h * 0.5;
    let dt = dk * st.k.signum() * g.h * 0.5;
    let (l, h) = (st.e - t, st.e + t);
    let (dl, dh) = (de - dt, de + dt);
    let mut win = (0., 0., 0);
    if l < 0. {
        let (limit, dlimit) = if h < 0. {
            (
                0.0035 - 0.0015 * h / l,
                -0.0015 * (dh * l - h * dl) / (l * l),
            )
        } else {
            (0.0035, 0.)
        };
        win = (
            -l / limit,
            (-dl * limit + l * dlimit) / (limit * limit),
            1 + 2 * usize::from(h < 0.) + usize::from(st.k < 0.),
        );
    }
    for (i, &(_, z)) in strip.bars.iter().enumerate() {
        let e = st.e + st.k * z;
        let v = e.abs() / 0.025;
        if v > win.0 {
            win = (
                v,
                e.signum() * (de + dk * z) / 0.025,
                5 + 2 * i + usize::from(e < 0.),
            );
        }
    }
    (win.1.is_finite() && (score - win.0).abs() < 1e-9).then_some(Point {
        angle,
        score,
        slope: win.1,
        branch: win.2,
    })
}

pub(super) fn early() -> bool {
    EARLY.get().unwrap_or(true)
}
// Сохраняем целые углы для повторных проверок в оптимизаторе площадей.
// Производную считаем из тех же решений, что и на сетке 15°.
pub(super) fn bracket(
    grid: &mut SearchGrid<'_>,
    s: State,
    j: usize,
    u: &mut [f64; 180],
    cache: &mut [Option<ndm::State>; 180],
) -> Result<bool, usize> {
    if j % 90 == 0 || s.f.m == [0.; 3] {
        return Ok(false);
    }
    let mut at = |i: usize| -> Result<Option<Point>, usize> {
        let st = if let Some(v) = cache[i] {
            v
        } else {
            let v = grid.equilibrium(s, i)?;
            cache[i] = Some(v);
            v
        };
        let (strip, sec) = grid.strips[i].as_ref().unwrap();
        let mut sec = *sec;
        s.duration.apply(&mut sec, grid.g.settings.concrete_factors);
        let p = gradient(
            grid.g,
            grid.rows,
            s,
            (i as f64).to_radians(),
            strip,
            sec,
            st,
        );
        if let Some(v) = p {
            u[i] = v.score;
        }
        Ok(p)
    };
    let Some(mid) = at(j)? else { return Ok(false) };
    let mut lo = if mid.slope > 0. { j } else { j - 15 };
    let mut hi = lo + 15;
    if lo % 90 == 0 {
        lo += 1
    }
    if hi % 90 == 0 {
        hi -= 1
    }
    let (Some(mut l), Some(mut r)) = (at(lo)?, at(hi)?) else {
        return Ok(false);
    };
    if l.slope <= 0. || r.slope >= 0. || l.branch != mid.branch || r.branch != mid.branch {
        return Ok(false);
    }
    for _ in 0..5 {
        if hi - lo <= 1 {
            break;
        }
        let i = lo
            + (((hi - lo) as f64 * l.slope / (l.slope - r.slope)).round() as usize)
                .clamp(1, hi - lo - 1);
        let Some(p) = at(i)? else { return Ok(false) };
        if p.branch != mid.branch || p.slope > l.slope || p.slope < r.slope {
            return Ok(false);
        }
        if p.slope > 0. {
            lo = i;
            l = p
        } else {
            hi = i;
            r = p
        }
    }
    if hi - lo > 1 {
        return Ok(false);
    }
    let best = if l.score >= r.score { lo } else { hi };
    let Some(left) = at(best - 1)? else {
        return Ok(false);
    };
    let Some(right) = at((best + 1) % 180)? else {
        return Ok(false);
    };
    if l.score.max(r.score) < mid.score.max(left.score).max(right.score) {
        return Ok(false);
    }
    Ok(true)
}

// Оба края уже ограничены целыми градусами. На смене определяющей
// ветви, у осей и при вырождении передаём интервал прежнему поиску.
fn solve(g: &Group, rows: &RowLayout, s: State, j: usize) -> Result<Option<Point>, Direction> {
    if j % 90 == 0 || s.f.m == [0.; 3] {
        return Ok(None);
    }
    let center = (j as f64).to_radians();
    let step = 1_f64.to_radians();
    let Some(mut left) = point(g, rows, s, center - step)? else {
        return Ok(None);
    };
    let Some(mut right) = point(g, rows, s, center + step)? else {
        return Ok(None);
    };
    if left.slope <= 0. || right.slope >= 0. || left.branch != right.branch {
        return Ok(None);
    }
    for _ in 0..7 {
        let fraction = left.slope / (left.slope - right.slope);
        let x = left.angle + fraction.clamp(0.08, 0.92) * (right.angle - left.angle);
        let Some(p) = point(g, rows, s, x)? else {
            return Ok(None);
        };
        if p.branch != left.branch || p.slope > left.slope || p.slope < right.slope {
            return Ok(None);
        }
        if p.slope.abs() < 1e-7 || (right.angle - left.angle) < 0.002_f64.to_radians() {
            if p.score + 1e-8 < left.score.max(right.score) {
                return Ok(None);
            }
            return Ok(Some(p));
        }
        if p.slope > 0. {
            left = p;
        } else {
            right = p;
        }
    }
    Ok(None)
}
pub(super) fn refine_at(
    g: &Group,
    rows: &RowLayout,
    s: State,
    j: usize,
) -> Result<bool, Direction> {
    match solve(g, rows, s, j) {
        Ok(Some(_)) => Ok(true),
        Ok(None) => Ok(false),
        Err(d) => Err(d),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn setup() -> (Shell, RowLayout) {
        let sh = Shell::plate(
            500.,
            Settings {
                concrete: 5,
                steel: 0,
                maximum_percent: Some(10.),
                ..Default::default()
            },
        );
        let rows = std::array::from_fn(|i| {
            vec![
                BarRow {
                    cover_mm: 36. + 7. * i as f64,
                    area_cm2: 25. + i as f64,
                    diameter_mm: Some(20.),
                },
                BarRow {
                    cover_mm: 91. + 4. * i as f64,
                    area_cm2: 14. - i as f64,
                    diameter_mm: Some(16.),
                },
            ]
        });
        (sh, rows)
    }
    #[test]
    fn policy_is_scoped_to_one_design() {
        let wall = Shell::wall(300., Settings::default(), 4.25, 3.4);
        let slab = Shell::plate(1100., Settings::default());
        for (shell, method, want) in [
            (wall, DesignMethod::Angular, false),
            (wall, DesignMethod::Combined, true),
            (slab, DesignMethod::Angular, true),
            (slab, DesignMethod::Combined, true),
        ] {
            let _guard = shell.selection_scope(method);
            assert_eq!(early(), want);
        }
        assert_eq!(EARLY.get(), None);
    }
    #[test]
    fn angle_derivative_multilayer() {
        let (sh, rows) = setup();
        let mut count = 0;
        let mut comp = 0;
        let mut max = 0_f64;
        for f in [
            Forces {
                n: [-3600., -4300., 500.],
                m: [61., -75., 30.],
            },
            Forces {
                n: [250., -500., 140.],
                m: [125., -230., 51.],
            },
            Forces {
                n: [830., 690., 85.],
                m: [48., -45., 4.],
            },
        ] {
            let d = Demand {
                id: 3,
                design: f,
                design_long: f,
                normative: Forces::default(),
                normative_long: Forces::default(),
            };
            let (g, _) = prepare(&sh, &rows, &[d]).unwrap();
            for duration in [Duration::Short, Duration::Sustained] {
                let s = State { id: 3, duration, f };
                for j in 0..180 {
                    let a = (j as f64 + 0.32).to_radians();
                    let delta = 1e-5;
                    let [Some(l), Some(v), Some(h)] =
                        [a - delta, a, a + delta].map(|x| point(&g, &rows, s, x).ok().flatten())
                    else {
                        continue;
                    };
                    if l.branch != v.branch || h.branch != v.branch {
                        continue;
                    }
                    let diff = ((h.score - l.score) / (2. * delta) - v.slope).abs();
                    max = max.max(diff);
                    count += 1;
                    if (3..=4).contains(&v.branch) {
                        comp += 1;
                    }
                    assert!(diff < 1e-4, "{j} {v:?} {diff}");
                }
            }
        }
        eprintln!("checked={count} compression={comp} max={max:e}");
        assert!(count >= 1000 && comp >= 300);
    }
    #[test]
    fn peak_on_isotropic_layout_matches_principal_direction() {
        let (sh, mut rows) = setup();
        rows[2] = rows[0].clone();
        rows[3] = rows[1].clone();
        let theta = 42.37_f64.to_radians();
        let (s, c) = theta.sin_cos();
        let f = Forces {
            n: [0.; 3],
            m: [160. * c * c, 160. * s * s, 160. * c * s],
        };
        let d = Demand {
            id: 1,
            design: f,
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        };
        let (g, _) = prepare(&sh, &rows, &[d]).unwrap();
        let state = State {
            id: 1,
            duration: Duration::Short,
            f,
        };
        let p = solve(&g, &rows, state, 42).unwrap().unwrap();
        eprintln!("peak={}", p.angle.to_degrees());
        assert!((p.angle - theta).abs() < 0.0001_f64.to_radians());
        assert!(solve(&g, &rows, state, 90).unwrap().is_none());
        let mut grid = SearchGrid {
            g: &g,
            rows: &rows,
            strips: (0..180).map(|_| None).collect(),
        };
        let mut scores = [-1.; 180];
        let mut cache = [None; 180];
        assert!(bracket(&mut grid, state, 45, &mut scores, &mut cache).unwrap());
        assert!(scores[42] > scores[41] && scores[42] > scores[43]);
        assert!(cache[41..=43].iter().all(Option::is_some));
        assert!(!bracket(&mut grid, state, 0, &mut scores, &mut cache).unwrap());
        // Последний градус перед осью. Правый сосед 179° — это 0°.
        let (s, c) = 178.75_f64.to_radians().sin_cos();
        let near_axis = State {
            f: Forces {
                n: [0.; 3],
                m: [160. * c * c, 160. * s * s, 160. * c * s],
            },
            ..state
        };
        let mut cache = [None; 180];
        let mut scores = [-1.; 180];
        assert!(!bracket(&mut grid, near_axis, 165, &mut scores, &mut cache).unwrap());
        assert!(cache[0].is_some());
    }
}
