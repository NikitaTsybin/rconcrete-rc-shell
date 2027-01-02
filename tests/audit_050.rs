use rconcrete_rc_shell::*;

fn wall() -> Shell {
    Shell::wall(
        200.,
        Settings {
            concrete: 2,
            steel: 0,
            asbx: 35.,
            astx: 35.,
            asby: 35.,
            asty: 35.,
            wall_eccentricity: WallEccentricity::Add,
            ..Settings::default()
        },
        3.6,
        3.6,
    )
}

fn demand(p: f64, m: f64, pl: f64, ml: f64) -> Demand {
    let load = |p: f64, m: f64| Forces {
        n: [0., -p, 0.],
        m: [0., m, 0.],
    };
    Demand {
        id: 53,
        design: load(p, m),
        design_long: load(pl, ml),
        normative: Forces::default(),
        normative_long: Forces::default(),
    }
}

#[test]
fn smaller_same_sign_moment_governs_in_both_models_and_on_both_faces() {
    for mode in [layered::Displacement::Full, layered::Displacement::Scalar] {
        layered::displacement(mode);
        check_moment_limit(mode);
    }
}
fn check_moment_limit(mode: layered::Displacement) {
    let mut w = wall();
    w.second_order = true;
    let p = 4958.5131;
    let m = 65.09151;
    for sign in [1., -1.] {
        let a = if sign > 0. {
            [2., 2., 4., 50.]
        } else {
            [2., 2., 50., 4.]
        };
        let d = demand(p, sign * m, 0., 0.);
        let strip = w.strip(d, a, std::f64::consts::FRAC_PI_2).unwrap();
        assert!((strip.design[1] - (sign * m + 0.01 * p)).abs() < 1e-8);
        assert!((strip.design_reverse.unwrap()[1] - (sign * m - 0.01 * p)).abs() < 1e-8);
        let v = w.check(&[d], a).unwrap();
        assert!(v.strength_failure.is_some());
        assert!(!v.passed());
        let fail = w.check_layered_strength(&[d], a).unwrap().unwrap();
        assert_eq!(fail.reverse, sign > 0.);
        assert!(!fail.sustained);
        let layered::StrengthReport::Exhausted(limit) = fail.report else {
            panic!("Ожидался предел на луче")
        };
        let expected = if mode == layered::Displacement::Full {
            0.67719672
        } else {
            0.67841135
        };
        assert!((limit.lambda - expected).abs() < 1e-6);
        assert!(
            matches!(limit.governing, layered::Governing::Concrete{face,..} if face as f64 == -sign)
        );
        let mut reference = w;
        reference.settings.wall_eccentricity = WallEccentricity::Included;
        for branch in [1., -1.] {
            let loads = [demand(p, sign * (m + branch * p * 0.01), 0., 0.)];
            assert_eq!(reference.check(&loads, a).unwrap().passed(), branch > 0.);
            assert_eq!(
                reference
                    .check_layered_strength(&loads, a)
                    .unwrap()
                    .is_none(),
                branch > 0.
            );
        }
    }
}

#[test]
fn add_matches_explicit_load_pairs_with_different_covers_and_sustained_signs() {
    let mut w = wall();
    w.settings.asby = 24.;
    w.settings.asty = 55.;
    let mut reference = w;
    reference.settings.wall_eccentricity = WallEccentricity::Included;
    let a = [4., 4., 7., 13.];
    for (m, ml) in [
        (31., 12.),
        (-31., -12.),
        (31., -9.),
        (-31., 9.),
        (31., 1.),
        (-31., 1.),
        (3., 16.),
    ] {
        let d = demand(1000., m, 400., ml);
        let both = w.check(&[d], a).unwrap();
        assert_eq!(both.wall_effects.len(), 4);
        for b in [1., -1.] {
            let r = reference
                .check(&[demand(1000., m + b * 10., 400., ml + b * 4.)], a)
                .unwrap();
            for e in r.wall_effects {
                let s = both
                    .wall_effects
                    .iter()
                    .find(|f| f.reverse == (b < 0.) && f.long_term == e.long_term)
                    .unwrap();
                for (u, v) in [
                    (s.m0_kn_m_per_m, e.m0_kn_m_per_m),
                    (s.d_kn_m2, e.d_kn_m2),
                    (s.ncr_kn_m, e.ncr_kn_m),
                    (s.eta, e.eta),
                    (s.my_kn_m_per_m, e.my_kn_m_per_m),
                ] {
                    assert!(
                        (u - v).abs() <= 1e-9 * v.abs().max(1.),
                        "M={m}, Ml={ml}, b={b}, {u} != {v}"
                    );
                }
            }
        }
    }
}

#[test]
fn add_retains_zero_at_exact_cancellation() {
    let w = wall();
    for m in [-10., 10.] {
        let v = w
            .check(&[demand(1000., m, 500., m * 0.5)], [10.; 4])
            .unwrap();
        assert_eq!(v.wall_effects.len(), 4);
        for e in v.wall_effects {
            let b = if e.reverse { -1. } else { 1. };
            assert_eq!(
                e.m0_kn_m_per_m,
                (m + b * 10.) * if e.long_term { 0.5 } else { 1. }
            );
            assert!(e.d_kn_m2.is_finite() && e.eta > 1.);
        }
    }
}

#[test]
fn final_wood_check_depends_on_the_requested_method() {
    // Сечение 50100000. Оба расчёта НДМ проходят, но нет допустимого K.
    let shell = Shell::plate(
        1000.,
        Settings {
            concrete: 7,
            steel: 0,
            asbx: 40.,
            astx: 59.,
            asby: 50.,
            asty: 91.,
            ..Default::default()
        },
    );
    let rows: RowLayout = [
        (40., 15.70796327, 20.),
        (59., 25.44690049, 18.),
        (50., 12.72345025, 18.),
        (91., 53.61651462, 32.),
    ]
    .map(|(cover_mm, area_cm2, d)| {
        vec![BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: Some(d),
        }]
    });
    let load = |n, m| Forces { n, m };
    let d = [Demand {
        id: 50100000,
        design: load(
            [1.05910, -0.08477, 1.58634],
            [215.98809, -334.92215, -621.42477],
        ),
        design_long: load(
            [1.01427, -0.08118, 1.51919],
            [206.84456, -320.74372, -595.11768],
        ),
        normative: load(
            [0.82404, -0.06595, 1.23426],
            [168.05074, -260.58804, -483.50300],
        ),
        normative_long: load(
            [0.75354, -0.06031, 1.12867],
            [153.67407, -238.29484, -442.13952],
        ),
    }];
    assert!(shell.check_rows(&d, &rows).unwrap().passed());
    assert!(shell
        .check_layered_strength_rows(&d, &rows)
        .unwrap()
        .is_none());
    assert!(!shell
        .wood_limit(&d, &rows, WoodRule::Variable)
        .unwrap()
        .unwrap()
        .passed());
    // Для существующих площадей запрошен только добор. Слоистая ПС1
    // проходит, поэтому не запускается даже заведомо неуспешный Вуд K.
    assert!(shell
        .supplement_layered_strength_if_needed(&d, &rows, &rows, [None; 4], DesignMethod::Combined)
        .unwrap()
        .is_none());
    // Из сырых рядов строится новый отчёт с первичной проверкой метода.
    let by_method =
        |method| shell.supplement_layered_strength_with_method(&d, &rows, &rows, [None; 4], method);
    assert_eq!(by_method(DesignMethod::Angular).unwrap().rows, rows);
    for method in [
        DesignMethod::Combined,
        DesignMethod::Variable,
        DesignMethod::Classic,
    ] {
        let error = by_method(method).err().unwrap();
        assert!(
            error.contains("Вуд") && error.contains("50100000"),
            "{error}"
        );
    }
    let error = shell
        .supplement_layered_strength(&d, &rows, &rows, [None; 4])
        .err()
        .unwrap();
    assert!(error.contains("Вуд K"), "{error}");
}

#[test]
fn add_sizing_passes_both_explicit_moments_for_every_method() {
    let limits: RowLayout = std::array::from_fn(|_| {
        vec![BarRow {
            cover_mm: 35.,
            area_cm2: 100.,
            diameter_mm: Some(16.),
        }]
    });
    let mut w = wall();
    w.second_order = true;
    let mut reference = w;
    reference.settings.wall_eccentricity = WallEccentricity::Included;
    for sign in [1., -1.] {
        let d = [demand(4958.5131, 65.09151 * sign, 0., 0.)];
        let explicit = [1., -1.].map(|b| {
            let mut x = demand(4958.5131, 65.09151 * sign + b * 49.585131, 0., 0.);
            x.id = if b > 0. { 1 } else { 2 };
            x
        });
        for method in [
            DesignMethod::Angular,
            DesignMethod::Classic,
            DesignMethod::Variable,
            DesignMethod::Combined,
        ] {
            let v = w
                .design_rows_with_method(&d, &limits, [None; 4], method)
                .unwrap();
            assert!(
                reference.check_rows(&explicit, &v.rows).unwrap().passed(),
                "{method:?}"
            );
        }
        let v = layered::design(w, &d, &limits, [None; 4]).unwrap();
        assert!(reference
            .check_layered_strength_rows(&explicit, &v.rows)
            .unwrap()
            .is_none());
    }
}

#[test]
fn saturated_layered_predictor_still_checks_actual_capacity() {
    let mut p = Shell::plate(
        400.,
        Settings {
            diameter_mm: 16.,
            asbx: 30.,
            astx: 30.,
            asby: 55.,
            asty: 55.,
            ..Settings::default()
        },
    );
    let load = |k: f64| Forces {
        n: [44.32, -190.78, 11.72].map(|n| n * k),
        m: [-61.57, -28.67, 23.34].map(|m| m * k),
    };
    let d = Demand {
        id: 1,
        design: load(1.),
        design_long: load(0.8),
        normative: load(0.85),
        normative_long: load(0.65),
    };
    let limits = [30., 30., 55., 55.].map(|cover_mm| {
        vec![BarRow {
            cover_mm,
            area_cm2: 100.,
            diameter_mm: Some(16.),
        }]
    });
    for cap in [4.85, 4.9, 4.95, 5.] {
        p.settings.maximum_percent = Some(cap / 40.);
        let result = layered::design(p, &[d], &limits, [None; 4]).unwrap();
        for rows in [&result.strength, &result.rows] {
            assert!(rows
                .iter()
                .all(|g| g.iter().map(|r| r.area_cm2).sum::<f64>() <= cap + 1e-10));
        }
        assert!(layered::Section::new(&p, &result.rows)
            .unwrap()
            .check(d)
            .unwrap()
            .passed());
    }
    // Если доступен только фон, определяющее сочетание действительно не проходит.
    p.settings.maximum_percent = Some(0.1);
    let error = layered::design(p, &[d], &limits, [None; 4]).err().unwrap();
    assert!(error.contains("ПС1"), "{error}");
}

#[test]
fn layered_search_redistributes_before_crack_top_up_near_concrete_limit() {
    let shell = Shell::plate(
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
    let limits = [30., 30., 50., 50.].map(|cover_mm| {
        vec![BarRow {
            cover_mm,
            area_cm2: 50.,
            diameter_mm: Some(16.),
        }]
    });
    for (scale, upper) in [(1.005, 52.), (1.04, 62.6)] {
        let load = |k: f64| Forces {
            n: [26.26, -38.2, -83.53].map(|x| (x * scale) * k),
            m: [18.8, -49.79, -29.02].map(|x| (x * scale) * k),
        };
        let d = Demand {
            id: 1,
            design: load(1.),
            design_long: load(0.8),
            normative: load(0.85),
            normative_long: load(0.65),
        };
        let result = layered::design(shell, &[d], &limits, [None; 4]).unwrap();
        let sum = result
            .rows
            .iter()
            .flatten()
            .map(|r| r.area_cm2)
            .sum::<f64>();
        assert!(sum < upper, "нагрузка {scale}, сумма {sum}");
        assert!(shell
            .check_layered_strength_rows(&[d], &result.strength)
            .unwrap()
            .is_none());
        assert!(layered::Section::new(&shell, &result.rows)
            .unwrap()
            .check(d)
            .unwrap()
            .passed());
        for (base, final_rows) in result.strength.iter().zip(&result.rows) {
            assert!(final_rows[0].area_cm2 >= base[0].area_cm2);
            assert!(final_rows[0].area_cm2 <= 50.);
        }
    }
}
