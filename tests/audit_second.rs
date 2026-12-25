use rconcrete_rc_shell::*;

fn load(f: Forces) -> Demand {
    let q = |x: f64| Forces {
        n: f.n.map(|v| v * x),
        m: f.m.map(|v| v * x),
    };
    Demand {
        id: 7,
        design: f,
        design_long: q(0.8),
        normative: q(0.85),
        normative_long: q(0.65),
    }
}
fn controls(k: f64) -> (Shell, [Demand; 1], RowLayout) {
    let p = Shell::plate(
        160.,
        Settings {
            asbx: 30.,
            astx: 30.,
            asby: 50.,
            asty: 50.,
            diameter_mm: 16.,
            ..Settings::default()
        },
    );
    let d = load(Forces {
        n: [26.26, -38.2, -83.53].map(|x| x * k),
        m: [18.8, -49.79, -29.02].map(|x| x * k),
    });
    let lim = std::array::from_fn(|i| {
        vec![BarRow {
            cover_mm: if i < 2 { 30. } else { 50. },
            area_cm2: 50.,
            diameter_mm: Some(16.),
        }]
    });
    (p, [d], lim)
}
fn total(a: &RowLayout) -> f64 {
    a.iter().flatten().map(|r| r.area_cm2).sum()
}

#[test]
fn opt_in_check_preserves_the_strip_result() {
    let (p, d, lim) = controls(1.);
    let r = p.design_rows(&d, &lim).unwrap();
    assert!(r.verification.passed());
    let bad = p.check_layered_strength_rows(&d, &r.rows).unwrap().unwrap();
    assert_eq!(bad.combination, 7);
    assert!(!bad.sustained);
    assert!(matches!(bad.report,layered::StrengthReport::Equilibrium(s) if s.compression_exceeded));
    let a = p.design(&d).unwrap();
    assert!(a.verified && p.check_layered_strength(&d, a.areas).unwrap().is_some());
    let repaired = p
        .supplement_layered_strength_if_needed(&d, &r.rows, &lim, [None; 4], DesignMethod::Combined)
        .unwrap()
        .expect("требуется увеличение площадей");
    assert_ne!(repaired.rows, r.rows);
    let unchanged = p
        .supplement_layered_strength_if_needed(
            &d,
            &repaired.rows,
            &lim,
            [None; 4],
            DesignMethod::Combined,
        )
        .unwrap();
    assert!(unchanged.is_none());
    let repaired = unchanged.unwrap_or(repaired);
    assert!(repaired.verification.passed());
    assert!(p
        .wood_limit(&d, &repaired.rows, WoodRule::Variable)
        .unwrap()
        .unwrap()
        .passed());
    assert!(p
        .check_layered_strength_rows(&d, &repaired.rows)
        .unwrap()
        .is_none());
    Shell::require_strength_rows(&r.rows, &repaired.rows).unwrap();
    assert!(p
        .supplement_layered_strength(&d, &r.rows, &r.rows, [None; 4])
        .is_err());
    assert_eq!(p.design_rows(&d, &lim).unwrap().rows, r.rows);
    assert!(p.check_layered_strength_rows(&[], &r.rows).is_err());
}

#[test]
fn coupled_repair_preserves_strength_rows_and_checks_both_states() {
    let mut prev = 0.;
    for k in [0.98, 1., 1.01, 1.02] {
        let (p, d, lim) = controls(k);
        let r = layered::design(p, &d, &lim, [None; 4]).unwrap();
        let sum = total(&r.rows);
        if k == 1. {
            assert!(sum < 50.5, "{sum}");
        }
        assert!(sum > prev && sum < 58., "{k} {sum}");
        prev = sum;
        Shell::require_strength_rows(&r.strength, &r.rows).unwrap();
        assert!(p
            .check_layered_strength_rows(&d, &r.strength)
            .unwrap()
            .is_none());
        assert!(layered::Section::new(&p, &r.rows)
            .unwrap()
            .check(d[0])
            .unwrap()
            .passed());
    }
}
#[test]
fn warnings_do_not_override_user_input() {
    let (mut p, d, mut lim) = controls(1.);
    p.thickness_mm = 200.;
    let a = p.check(&d, [450.; 4]).unwrap();
    assert!(a
        .warnings
        .contains(&Review::HighReinforcement { percent: 90. }));
    assert!(p.check(&d, [500.; 4]).is_err());
    assert!(p.check(&d, [10.; 4]).unwrap().warnings.is_empty());
    let mut w = Shell::wall(200., p.settings, 3.6, 3.6);
    let zero = [load(Forces::default())];
    assert!(w
        .check(&zero, [3.; 4])
        .unwrap()
        .warnings
        .contains(&Review::WallGammaB3Unity));
    assert!(w
        .design(&zero)
        .unwrap()
        .warnings
        .contains(&Review::WallGammaB3Unity));
    for g in &mut lim {
        g[0].area_cm2 = 450.;
    }
    let r = layered::design(w, &zero, &lim, [None; 4]).unwrap();
    assert_eq!(r.warnings, [Review::WallGammaB3Unity]);
    w.settings.concrete_factors.gamma_b3 = 0.85;
    assert!(w.check(&zero, [3.; 4]).unwrap().warnings.is_empty());
}
#[test]
fn add_checks_both_directions_even_for_small_signed_moments() {
    let w = Shell::wall(
        200.,
        Settings {
            asbx: 35.,
            astx: 35.,
            asby: 35.,
            asty: 35.,
            wall_eccentricity: WallEccentricity::Add,
            ..Settings::default()
        },
        3.6,
        3.6,
    );
    let demand = |m| {
        [load(Forces {
            n: [0., -2400., 0.],
            m: [0., m, 0.],
        })]
    };
    let base = w.design(&demand(0.)).unwrap();
    let lim = std::array::from_fn(|_| {
        vec![BarRow {
            cover_mm: 35.,
            area_cm2: 100.,
            diameter_mm: Some(12.),
        }]
    });
    for m in [-0.001, 0., 0.001] {
        let d = demand(m);
        let r = w.design(&d).unwrap();
        let v = w.check(&d, r.areas).unwrap();
        assert_eq!(v.wall_effects.len(), 4);
        for e in v.wall_effects {
            let f = if e.long_term { 0.8 } else { 1. };
            let moment = f * (m + if e.reverse { -24. } else { 24. });
            assert!((e.m0_kn_m_per_m - moment).abs() < 1e-8);
        }
        assert!((r.areas.iter().sum::<f64>() - base.areas.iter().sum::<f64>()).abs() < 0.03);
        assert!(w.check(&demand(0.), r.areas).unwrap().passed());
        let l = layered::design(w, &d, &lim, [None; 4]).unwrap();
        assert!(w
            .check_layered_strength_rows(&d, &l.rows)
            .unwrap()
            .is_none());
        assert!(l.rows[2..].iter().all(|g| g[0].area_cm2 > 5.));
    }
    assert_eq!(
        w.check(&demand(24.), [20.; 4]).unwrap().wall_effects.len(),
        4
    );
}

#[test]
fn wall_40628_requires_equilibrium_at_the_original_load() {
    let wall = Shell::wall(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            asbx: 48.,
            astx: 48.,
            asby: 70.,
            asty: 70.,
            diameter_mm: 28.,
            concrete_factors: ConcreteFactors {
                gamma_b3: 0.85,
                ..Default::default()
            },
            ..Default::default()
        },
        4.25,
        3.4,
    );
    let f = |v: [f64; 6]| Forces {
        n: std::array::from_fn(|i| v[i] * 9.80665 * 0.3),
        m: std::array::from_fn(|i| v[i + 3] * 9.80665),
    };
    let d = Demand {
        id: 51368,
        design: f([-27.746, -42.259, 43.253, 0.10199, 0.50231, -0.05943]),
        design_long: f([-21.058, -38.964, 23.83, 0.06773, 0.32948, -0.08677]),
        normative: Forces::default(),
        normative_long: Forces::default(),
    };
    let st = wall.strip(d, [3.; 4], std::f64::consts::FRAC_PI_2).unwrap();
    let mut p = d.design;
    p.m[1] = st.design[1];

    let rows = std::array::from_fn(|i| {
        vec![BarRow {
            cover_mm: if i < 2 { 48. } else { 70. },
            area_cm2: 3.,
            diameter_mm: None,
        }]
    });
    let s = layered::Section::new(
        &Shell {
            second_order: true,
            ..wall
        },
        &rows,
    )
    .unwrap();

    let result = s.strength(p, false).unwrap();
    assert!(result.passed());
    let f = s.resultants(result.q, layered::Stage::Design);
    for (actual, expected) in f.n.into_iter().chain(f.m).zip(p.n.into_iter().chain(p.m)) {
        assert!((actual - expected).abs() < 1e-6);
    }
    assert!(wall
        .check_layered_strength_rows(&[d], &rows)
        .unwrap()
        .is_none());
}
