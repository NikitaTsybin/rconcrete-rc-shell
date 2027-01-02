use super::*;
fn sec() -> Section {
    let sh = Shell::plate(
        300.,
        Settings {
            concrete: 5,
            ..Default::default()
        },
    );
    let rows = std::array::from_fn(|i| {
        vec![BarRow {
            area_cm2: 15.,
            cover_mm: 30. + 5. * i as f64,
            diameter_mm: Some(20.),
        }]
    });
    Section::new(&sh, &rows).unwrap()
}
#[test]
fn onset_matches_independent_load_bisection() {
    let s = sec();
    for f in [
        Load {
            n: [1300., 0., 0.],
            m: [0.; 3],
        },
        Load {
            n: [1000., 1100., 250.],
            m: [6., -3., 5.],
        },
        Load {
            n: [80., -100., 155.],
            m: [80., 13., -23.],
        },
        Load {
            n: [0., 0., 0.],
            m: [80., 0., 0.],
        },
    ] {
        let c = s.service(f, Load::default()).unwrap().crack_full.unwrap();
        let target = s.target(f).unwrap();
        let (mut lo, mut hi) = (0., 1.);
        for _ in 0..34 {
            let t = (lo + hi) * 0.5;
            let v = s.solve(target.map(|x| x * t), Stage::Before, None).unwrap();
            if limit::boundary(v.q, true).is_some() {
                hi = t;
            } else {
                lo = t;
            }
        }
        assert!((c.lambda - hi).abs() < 2e-8, "{} {}", c.lambda, hi);
        for (stage, state) in [(Stage::Before, c.before), (Stage::Cracked, c.after)] {
            let v = s.response(state.q, s.material(stage));
            for i in 0..6 {
                assert!((v[i] - target[i] * c.lambda).abs() < 1e-6);
            }
        }
    }
}
#[test]
fn tangent_matches_uniform_state() {
    let s = sec();
    for stage in [Stage::Design, Stage::Before, Stage::Cracked] {
        let m = s.material(stage);
        let q = [-0.8, 0.04, -0.22, 0., 0., 0.];
        let a = s.tangent(q, m);
        for i in 0..6 {
            let mut l = q;
            let mut r = q;
            l[i] -= 1e-6;
            r[i] += 1e-6;
            let u = s.response(l, m);
            let v = s.response(r, m);
            for j in 0..6 {
                let diff = (v[j] - u[j]) / 2e-6;
                assert!((diff - a[j][i]).abs() < 1e-3, "{i} {j} {diff} {}", a[j][i]);
            }
        }
    }
}

#[test]
fn same_response_reused_across_service_pairs_only_for_identical_loads() {
    let section = sec();
    let mut sweep = service::ServiceSweep::new(&section);
    let load = |mx| Load {
        n: [80., -100., 155.],
        m: [mx, 13., -23.],
    };
    for (f, l) in [(80., 50.), (80., 80.), (50., 50.), (80.0000000001, 50.)] {
        let expected = section.service(load(f), load(l)).unwrap();
        let actual = sweep.service(load(f), load(l)).unwrap();
        assert_eq!(expected.full.q, actual.full.q);
        assert_eq!(expected.sustained.q, actual.sustained.q);
        assert_eq!(expected.long_mm, actual.long_mm);
        assert_eq!(expected.short_mm, actual.short_mm);
        assert_eq!(expected.overstress, actual.overstress);
        for (x, y) in expected.rows.iter().zip(&actual.rows) {
            assert_eq!(x.full.width, y.full.width);
            assert_eq!(x.sustained.width, y.sustained.width);
        }
    }
}

#[test]
fn displacement_derivatives() {
    let mut sec = sec();
    sec.vectors = [0.0_f64, 30., 90., 135.]
        .iter()
        .map(|a| {
            let (s, c) = a.to_radians().sin_cos();
            [c * c, s * s, s * c]
        })
        .collect();
    for mode in [Displacement::Full, Displacement::Axial, Displacement::None] {
        displacement(mode);
        let mut skew = 0.0_f64;
        let mut maxdiff = 0.0_f64;
        for st in [
            Stage::Design,
            Stage::Sustained,
            Stage::Before,
            Stage::Cracked,
        ] {
            for q in [
                [-0.8, 0.04, -0.22, 0., 0., 0.],
                [-0.41, 0.36, 0.77, 0.62, 0.26, -0.57],
                [0.2, -0.18, 1.2, -0.3, 0.21, 6.1],
            ] {
                let material = sec.material(st);
                let exact = sec.derivatives(q, st);
                let tan = sec.tangent(q, material);
                for i in 0..6 {
                    let mut l = q;
                    let mut r = q;
                    l[i] -= 1e-5;
                    r[i] += 1e-5;
                    let lo = sec.response(l, material);
                    let hi = sec.response(r, material);
                    for j in 0..6 {
                        let diff = (hi[j] - lo[j]) / 2e-5;
                        let f = if j < 3 { 1. } else { -sec.h / 2000. };
                        let er = (diff * f - exact.state[j][i]).abs();
                        maxdiff = maxdiff.max(er);
                        assert!(
                            er < 0.003,
                            "{mode:?} {q:?} {i} {j} {diff} {} {er}",
                            exact.state[j][i]
                        );
                        if q[3..] == [0.; 3] {
                            assert!((diff - tan[j][i]).abs() < 0.001);
                        }
                        skew = skew.max(
                            (exact.state[j][i] / f
                                - exact.state[i][j] / if i < 3 { 1. } else { -sec.h / 2000. })
                            .abs(),
                        );
                    }
                }
                for k in 0..sec.rows.len() {
                    let a = sec.rows[k].area;
                    sec.rows[k].area = a + 1e-4;
                    let hi = sec.response(q, material);
                    sec.rows[k].area = a - 1e-4;
                    let lo = sec.response(q, material);
                    sec.rows[k].area = a;
                    for j in 0..6 {
                        let df = (hi[j] - lo[j]) / 2e-4 * if j < 3 { 1. } else { -sec.h / 2000. };
                        assert!((df - exact.bars[k][j]).abs() < 1e-5);
                    }
                }
            }
        }
        println!("{mode:?} max_error={maxdiff} skew={skew}");
        if mode == Displacement::Axial {
            assert!(skew > 0.1)
        } else {
            assert!(skew < 1e-8)
        }
    }
    displacement(Displacement::Scalar)
}
#[test]
fn displacement_transverse() {
    let s = sec();
    let q = [0., -2., 0., 0., 0., 0.];
    let m = s.material(Stage::Design);
    for mode in [Displacement::Full, Displacement::Axial, Displacement::None] {
        displacement(mode);
        let v = s.bar_delta(0, q, m);
        assert_eq!(v[1], if mode == Displacement::Full { m.rb } else { 0. });
        let v = s.bar_delta(2, q, m);
        assert_eq!(
            v[1],
            -400. + if mode == Displacement::None { 0. } else { m.rb }
        );
    }
    displacement(Displacement::Scalar)
}

#[test]
fn scalar_default_in_new_worker_and_axial_rotation() {
    std::thread::spawn(|| {
        assert_eq!(MODE.get(), Displacement::Scalar);
        displacement(Displacement::Axial);
        let b = [-12., -4., 3.];
        assert_eq!(removed(b, [1., 0., 0.]), [-12., 0., 0.]);
        assert_eq!(removed(b, [0., 1., 0.]), [0., -4., 0.]);
        // -12/2 -4/2 +3 = -5 MPa along the bar at 45 degrees.
        assert_eq!(removed(b, [0.5, 0.5, 0.5]), [-2.5, -2.5, -2.5]);
        assert_eq!(removed(b, [0.5, 0.5, -0.5]), [-5.5, -5.5, 5.5]);
        // Active 45° rotation of both the stress tensor and the X bar.
        assert_eq!(removed([-11., -5., -4.], [0.5, 0.5, 0.5]), [-6., -6., -6.]);
    })
    .join()
    .unwrap();
}
#[test]
fn same_physical_area_for_steel_and_longitudinal_concrete() {
    let mut s = sec();
    let m = s.material(Stage::Design);
    let q = [-2., -2., 0., 0., 0., 0.];
    for axis in [[1., 0., 0.], [0.5, 0.5, 0.5], [0.5, 0.5, -0.5]] {
        s.vectors[0] = axis;
        s.rows[0].area = 0.;
        let gross = s.response(q, m);
        s.rows[0].area = 10.;
        let net = s.response(q, m);
        for j in 0..3 {
            // 10 cm²/m × 0.1 × MPa = kN/m in the internal system.
            let delta = 0.1 * 10. * (-400. + m.rb) * axis[j];
            assert!((net[j] - gross[j] - delta).abs() < 1e-8);
            assert!((net[j + 3] - gross[j + 3] - delta * s.rows[0].t).abs() < 1e-8);
        }
    }
}

#[test]
fn sls_continuation_recomputes_boundary_and_cracked_equilibria() {
    use oriented::Spacing;
    use pr::ServiceStart::*;
    let old = sec();
    let mut new = sec();
    new.rows[0].area += 0.8;
    new.rows[2].area += 0.4;
    let full = Load {
        n: [80., -100., 155.],
        m: [80., 13., -23.],
    };
    let sustained = Load {
        n: [10., -50., 100.],
        m: [62., 8., -10.],
    };
    let prev = old.service(full, sustained).unwrap();
    let seeds = prev.seeds();
    assert!(seeds.iter().all(Option::is_some));
    let expected = new.service(full, sustained).unwrap();
    let saved = pr::start_mode();
    for mode in [Reuse, Predict] {
        pr::service_start(mode);
        let got = new
            .service_from(full, sustained, Spacing::Parallel, &new.rows, None, seeds)
            .unwrap();
        for (f, c, b, applied) in [
            (
                full,
                got.crack_full.unwrap(),
                expected.crack_full.as_ref().unwrap(),
                got.full,
            ),
            (
                sustained,
                got.crack_sustained.unwrap(),
                expected.crack_sustained.as_ref().unwrap(),
                got.sustained,
            ),
        ] {
            assert!((c.lambda - b.lambda).abs() < 2e-8);
            let target = new.target(f).unwrap();
            for (stage, state, k) in [
                (Stage::Before, c.before, c.lambda),
                (Stage::Cracked, c.after, c.lambda),
                (Stage::Cracked, applied, 1.),
            ] {
                let actual = new.response(state.q, new.material(stage));
                for j in 0..6 {
                    assert!((actual[j] - k * target[j]).abs() < 1e-6);
                }
            }
        }
        assert!((got.short_mm - expected.short_mm).abs() < 1e-7);
        assert!((got.long_mm - expected.long_mm).abs() < 1e-7);
        let zero = new
            .service_from(
                Load::default(),
                Load::default(),
                Spacing::Parallel,
                &new.rows,
                None,
                seeds,
            )
            .unwrap();
        assert!(zero.seeds().iter().all(Option::is_none));
        assert_eq!((zero.short_mm, zero.long_mm), (0., 0.));
    }
    pr::service_start(saved);
}
