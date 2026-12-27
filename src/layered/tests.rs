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
