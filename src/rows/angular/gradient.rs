//! Производная раскрытия по углу на гладкой ветви. Углы в радианах.
use super::*;
// Производная запаса до трещины e − β(κ). На этом участке сама ширина
// равна нулю, поэтому у неё нет информации о приближении к границе.
pub(super) fn onset_slope(scan: &Scan, f: Forces, a: f64) -> Option<f64> {
    let g = scan.g;
    let strip = ServiceRows::new(scan.rows, g.h, a, g.settings.diameter_mm);
    let sec = strip.section(g, true);
    let st = sec.trial_state(f.angle(a), &strip.bars)?;
    let [de, dq] = equilibrium(system(
        sec,
        &strip,
        scan.rows,
        a,
        st,
        true,
        [rate(f.n, a) * 1000., -rate(f.m, a) * 1e6 / g.h],
    )?)?;
    Some(de - beta_slope(st.k * g.h) * dq)
}
fn beta_slope(q: f64) -> f64 {
    let t = q.abs() * 0.5;
    q.signum()
        * (-0.5
            + if t < 0.000075 {
                0.00005 / (1e-8 + 0.0004 * t).sqrt()
            } else {
                0.
            })
}
fn rate(f: [f64; 3], a: f64) -> f64 {
    let (s, c) = (2. * a).sin_cos();
    (f[1] - f[0]) * s + 2. * f[2] * c
}
// Симметричная касательная для пары (N,-M/h), неизвестные e и q=κh.
fn system(
    sec: ndm::Section,
    strip: &ServiceRows,
    rows: &RowLayout,
    a: f64,
    st: ndm::State,
    tension: bool,
    load: [f64; 2],
) -> Option<[f64; 5]> {
    if st.residual > 1e-8 {
        return None;
    }
    let h = sec.h;
    let [mut x, mut y] = load;
    let [i, j, k] = sec.tangent(st.e, st.k, &strip.bars, tension);
    let s = (2. * a).sin();
    for (index, group) in rows.iter().enumerate() {
        let w = if index < 2 { -s } else { s };
        for r in group {
            let z = (r.cover_mm - h / 2.) * if index % 2 == 0 { 1. } else { -1. };
            let e = st.e + st.k * z;
            let f = 100. * w * r.area_cm2 * (sec.steel(e) - sec.concrete(e, tension));
            x -= f;
            y -= f * z / h;
        }
    }
    Some([i, j / h, k / (h * h), x, y])
}
fn equilibrium([i, j, k, x, y]: [f64; 5]) -> Option<[f64; 2]> {
    let det = i * k - j * j;
    if det > 1e-10 * (i * k).abs() {
        Some([(k * x - j * y) / det, (i * y - j * x) / det])
    } else {
        None
    }
}
#[derive(Clone, Copy, Debug, Default)]
struct Value {
    v: f64,
    d: f64,
    branch: u64,
}
// Активные ветви ограничений входят в подпись производной.
fn bound(x: (f64, f64), lo: (f64, f64), hi: (f64, f64), tag: &mut u64) -> (f64, f64) {
    *tag *= 3;
    if x.0 <= lo.0 {
        *tag += 1;
        lo
    } else if x.0 >= hi.0 {
        *tag += 2;
        hi
    } else {
        x
    }
}
fn widths(scan: &Scan, strip: &ServiceRows, a: f64, f: Forces) -> Option<Vec<Value>> {
    let mut trace = None;
    let g = scan.g;
    let h = g.h;
    let sec = strip.section(g, true);
    let load = f.angle(a);
    let (w, ratio, _, _, _, _) = strip
        .traced(g, load, &mut vec![], scan.law, None, Some(&mut trace))
        .ok()?;
    let Some(Trace {
        path,
        lambda,
        pre,
        crc,
        state,
    }) = trace
    else {
        return (ratio == 0.).then(|| vec![Value::default(); w.len()]);
    };
    if lambda == 0. || (lambda - 1.).abs() < 1e-7 || pre.k.abs() * h < 1e-11 {
        return None;
    }
    let [n, m] = [load[0] * 1000., -load[1] * 1e6 / h];
    let [dn, dm] = [rate(f.n, a) * 1000., -rate(f.m, a) * 1e6 / h];
    let sys = |st, t, l| system(sec, strip, scan.rows, a, st, t, l);
    // На луче e=βcrc(q/h). Дифференцируем два уравнения по q и λ.
    // Для постоянной N производная равна dN/dθ, а по λ она нулевая.
    let (n, dn0) = if path == CrackPath::FixedN {
        (0., dn)
    } else {
        (n, lambda * dn)
    };
    let [i, j, k, x, y] = sys(pre, true, [dn0, lambda * dm])?;
    let t = pre.k.abs() * h * 0.5;
    let b = beta_slope(pre.k * h);
    let (u, v) = (i * b + j, j * b + k);
    let det = n * v - m * u;
    if det.abs() <= 1e-11 * ((n * v).abs() + (m * u).abs()).max(1.) {
        return None;
    }
    let dq = (n * y - m * x) / det;
    let dl = (u * y - v * x) / det;
    let dc = equilibrium(sys(crc, false, [dn0 + n * dl, lambda * dm + m * dl])?)?;
    let ds = equilibrium(sys(state, false, [dn, dm])?)?;
    let mut tag = 1 + u64::from(t < 0.000075);
    let span = 0.6 * sec.rt / sec.eb;
    let low = state.e - state.k.abs() * h / 2.;
    let dlow = ds[0] - 0.5 * state.k.signum() * ds[1];
    let (phi, dp) = bound(
        (1.2 + 0.2 * low / span, 0.2 * dlow / span),
        (1., 0.),
        (1.2, 0.),
        &mut tag,
    );
    let xt = tensile_zone(h, pre);
    let dxt = if xt > 0. && xt < h {
        h * dq * (b - pre.e / (pre.k * h)) / (pre.k * h).abs()
    } else {
        0.
    };
    let mut at = [(0., 0.); 2];
    let mut dd = [0.; 2];
    let mut diameter = [0.; 2];
    let (sn, cs) = a.sin_cos();
    for face in 0..2 {
        let mut per = 0.;
        let mut dper = 0.;

        for (index, v, d) in [
            (face, cs * cs, -2. * sn * cs),
            (face + 2, sn * sn, 2. * sn * cs),
        ] {
            for r in &scan.rows[index] {
                let area = r.area_cm2;
                let diam = r.diameter_mm.unwrap_or(g.settings.diameter_mm);
                let z = (r.cover_mm - h / 2.) * if face == 0 { 1. } else { -1. };

                let positive = state.e + state.k * z > 0.;
                tag = tag.wrapping_mul(2) + u64::from(positive);
                if positive && v * area >= 1e-14 {
                    per += v * area / diam;
                    dper += d * area / diam;
                    at[face].0 += v * area;
                    at[face].1 += d * area;
                }
            }
        }
        if per > 0. {
            diameter[face] = equivalent_diameter(at[face].0, per);
            dd[face] = (at[face].1 - diameter[face] * dper) / per;
        }
    }
    let stress = |st: ndm::State, ds: [f64; 2], z: f64| {
        let s = 200000. * (st.e + st.k * z);
        (
            s.clamp(-sec.rsc, sec.rs),
            if s > -sec.rsc && s < sec.rs {
                200000. * (ds[0] + ds[1] * z / h)
            } else {
                0.
            },
        )
    };
    let mut values = Vec::new();
    for (i, &(_, z)) in strip.bars.iter().enumerate() {
        let face = usize::from(i >= strip.split);
        let (s, d) = stress(state, ds, z);
        if s <= 0. {
            values.push(Value::default());
            continue;
        }
        let mut active = tag;
        let (c, dc) = stress(crc, dc, z);
        let (eff, de) = bound(
            (s - 0.8 * c, d - 0.8 * dc),
            (0.2 * s, 0.2 * d),
            (s, d),
            &mut active,
        );
        let (height, dh) = bound(
            (xt, dxt),
            ((h - 2. * z.abs()).min(h / 2.), 0.),
            (h / 2., 0.),
            &mut active,
        );
        let (area, da) = at[face];
        let (diam, dd) = (diameter[face], dd[face]);
        let raw = 5. * height * diam / area;
        let dr = 5. * (dh * diam + height * dd) / area - raw * da / area;
        let lower = if diam > 10. {
            (10. * diam, 10. * dd)
        } else {
            (100., 0.)
        };
        let upper = if diam < 10. {
            (40. * diam, 40. * dd)
        } else {
            (400., 0.)
        };
        let (space, dsp) = bound((raw, dr), lower, upper, &mut active);
        let der = ((dp * eff + phi * de) * space + phi * eff * dsp) / 400000.;
        if !der.is_finite() || (phi * eff * space / 400000. - w[i]).abs() > 1e-9 {
            return None;
        }
        values.push(Value {
            v: w[i],
            d: der,
            branch: active,
        });
    }
    Some(values)
}

// Суммируем на одном физическом ряду, затем выбираем определяющий ряд.
fn peak(scan: &Scan, angle: f64, k: usize) -> Option<Value> {
    let a = angle.rem_euclid(PI);
    if (2. * a).sin().abs() < 1e-6 || scan.law != CrackLaw::FullTension {
        return None;
    }
    let strip = ServiceRows::new(scan.rows, scan.g.h, a, scan.g.settings.diameter_mm);
    let long = widths(scan, &strip, a, scan.case.long[0])?;
    let full = if k == 1 {
        widths(scan, &strip, a, scan.case.norm[0])?
    } else {
        vec![]
    };
    let mut best = Value::default();
    let mut next = 0_f64;
    for (i, b) in long.iter().enumerate() {
        let mut v = if k == 0 {
            let f = 1.4 / scan.g.settings.acrcl;
            Value {
                v: f * b.v,
                d: f * b.d,
                branch: b.branch,
            }
        } else {
            let u = full[i];
            let f = 1. / scan.g.settings.acrcsh;
            Value {
                v: (u.v + 0.4 * b.v) * f,
                d: (u.d + 0.4 * b.d) * f,
                branch: u.branch.rotate_left(32) ^ b.branch,
            }
        };
        v.branch = v.branch.wrapping_mul(257).wrapping_add(i as u64);
        if v.v > best.v {
            next = best.v;
            best = v
        } else {
            next = next.max(v.v)
        }
    }
    (best.v - next > 1e-11).then_some(best)
}
pub(super) fn stationary(
    scan: &mut Scan,
    l: Point,
    m: Point,
    r: Point,
    k: usize,
) -> Result<bool, Failure> {
    if l.state != m.state
        || m.state != r.state
        || m.width[k] <= 0.
        || (l.angle * 2. / PI).floor() != (r.angle * 2. / PI).floor()
    {
        return Ok(false);
    }
    let (mut lo, mut hi) = (l.angle, r.angle);
    let (Some(mut left), Some(mut right)) = (peak(scan, lo, k), peak(scan, hi, k)) else {
        return Ok(false);
    };
    if left.d <= 0. || right.d >= 0. || left.branch != right.branch {
        return Ok(false);
    }
    for _ in 0..7 {
        let a = lo + (hi - lo) * (left.d / (left.d - right.d)).clamp(0.03, 0.97);
        let Some(p) = peak(scan, a, k) else {
            return Ok(false);
        };
        if p.branch != left.branch || p.d > left.d || p.d < right.d {
            return Ok(false);
        }
        if p.d.abs() < 1e-8 || hi - lo < 1e-8 {
            if p.v + 1e-11 < m.width[k].max(left.v).max(right.v) {
                return Ok(false);
            }
            let real = scan.at(a)?;
            if real.state != m.state || (p.v - real.width[k]).abs() > 1e-9 {
                return Ok(false);
            }
            return Ok(true);
        }
        if p.d > 0. {
            lo = a;
            left = p
        } else {
            hi = a;
            right = p
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn derivative_inclined_width() {
        derivative_check(CrackPath::Proportional);
    }
    #[test]
    fn derivative_fixed_n() {
        derivative_check(CrackPath::FixedN);
    }
    fn derivative_check(crack_path: CrackPath) {
        let sh = Shell::plate(
            500.,
            Settings {
                concrete: 5,
                crack_path,
                steel: 0,
                maximum_percent: Some(10.),
                acrcl: 0.3,
                acrcsh: 0.4,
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
        let mut error = 0_f64;
        let mut count = 0;
        let mut lengths = [0; 2];
        for f in [
            Forces {
                n: [-400., 300., 35.],
                m: [240., -190., 65.],
            },
            Forces {
                n: [1400., 1090., 50.],
                m: [101., -109., 36.],
            },
            Forces {
                n: [1320., 1200., 47.],
                m: [21., -40., 5.],
            },
        ] {
            let d = Demand {
                id: 1,
                design: f,
                design_long: f,
                normative: f,
                normative_long: Forces {
                    n: f.n.map(|x| 0.89 * x),
                    m: f.m.map(|x| 0.85 * x),
                },
            };
            let (g, cases) = prepare(&sh, &rows, &[d]).unwrap();
            let mut scan = Scan {
                g: &g,
                case: &cases[0],
                rows: &rows,
                law: CrackLaw::FullTension,
                best: CrackReport::default(),
                memo: HashMap::new(),
            };
            for i in 0..180 {
                let a = (i as f64 + 0.38).to_radians();
                let step = 1e-5;
                for (k, length) in lengths.iter_mut().enumerate() {
                    let Some(v) = peak(&scan, a, k) else { continue };
                    let l = scan.at(a - step).unwrap();
                    let r = scan.at(a + step).unwrap();
                    let m = scan.at(a).unwrap();
                    assert!((m.width[k] - v.v).abs() < 1e-9);
                    let delta = ((r.width[k] - l.width[k]) / (2. * step) - v.d).abs();
                    assert!(delta < 0.0001, "{i} {k} {v:?} {delta}");
                    count += 1;
                    *length += 1;
                    error = error.max(delta);
                }
            }
        }
        eprintln!("width checked={count} samples={lengths:?} max={error:e}");
        assert!(lengths.iter().all(|i| *i
            > if crack_path == CrackPath::FixedN {
                50
            } else {
                200
            }));
    }
}
