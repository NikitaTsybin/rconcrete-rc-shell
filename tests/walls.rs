use rconcrete_rc_shell::*;
use std::collections::BTreeMap;

fn wall() -> Shell {
    Shell::wall(
        200.,
        Settings {
            asby: 35.,
            ..Settings::default()
        },
        3.,
        3.,
    )
}
fn load(n: f64, m: f64) -> Demand {
    let f = Forces {
        n: [0., -n, 0.],
        m: [0., m, 0.],
    };
    Demand {
        id: 7,
        design: f,
        design_long: f,
        normative: f,
        normative_long: f,
    }
}

#[test]
fn actual_vertical_layers_control_both_signs_and_durations() {
    let mut s = wall();
    let d = load(1000., 0.);
    let v = s.check(&[d], [10., 11., 5., 5.]).unwrap();
    assert_eq!(v.wall_effects.len(), 4);
    // Both vertical rows have a lever arm of 65 mm. Replace the concrete
    // at those levels before adding the steel contribution to D.
    let iy = 0.001 * 0.065_f64.powi(2);
    let d_ref = 30_000_000. / 6. * (0.2_f64.powi(3) / 12. - iy) + 140_000_000. * iy;
    let n_ref = std::f64::consts::PI.powi(2) * d_ref / 9.;
    let eta = 1. / (1. - 1000. / n_ref);
    for e in &v.wall_effects {
        assert!((e.d_kn_m2 - d_ref).abs() < 1e-4);
        assert!((e.ncr_kn_m - n_ref).abs() < 1e-3);
        assert!((e.eta - eta).abs() < 1e-5);
        assert!((e.my_kn_m_per_m - if e.reverse { -10. * eta } else { 10. * eta }).abs() < 1e-4);
    }
    let x = s.check(&[d], [3., 4., 5., 5.]).unwrap();
    assert_eq!(v.wall_effects[0].eta, x.wall_effects[0].eta);
    let strip = s
        .strip(d, [10., 11., 5., 5.], std::f64::consts::FRAC_PI_2)
        .unwrap();
    assert_eq!(strip.areas_cm2, [5., 5.]);
    assert_eq!(strip.design[0], -1000.);
    assert!((strip.design[1] - 10. * eta).abs() < 1e-4);
    assert_eq!(strip.design_reverse.unwrap()[1], -strip.design[1]);
    assert_eq!(strip.normative[1], 0.);
    s.second_order = true;
    assert!(s.check(&[d], [5.; 4]).unwrap().wall_effects.is_empty());
    s.second_order = false;
    s.settings.wall_height = false;
    assert!(s.check(&[d], [5.; 4]).unwrap_err().contains("wall_height"));
    assert!(s.design(&[d]).unwrap_err().contains("wall_height"));
}

#[test]
fn unstable_concrete_is_not_a_final_refusal() {
    let s = Shell::wall(
        200.,
        Settings {
            asby: 35.,
            maximum_percent: Some(2.),
            ..Settings::default()
        },
        4.8,
        4.8,
    );
    let d = load(1700., 0.);
    assert!(s.check(&[d], [2.; 4]).unwrap_err().contains("Ncr"));
    let c = s.design(&[d]).unwrap();
    let v = s.check(&[d], c.areas).unwrap();
    assert!(v.passed());
    assert!(v.wall_effects.iter().all(|e| e.ncr_kn_m > 1700.));
}

#[test]
fn nonzero_display_and_crack_correction_match_single_section() {
    let mut settings = Settings {
        wall_height: true,
        acrcl: 0.15,
        acrcsh: 0.2,
        ..Default::default()
    };
    let g = Group {
        id: 100,
        displays: vec![1],
        h: 220.,
        settings,
        wall: Some(Wall {
            surface: 12,
            height_m: 3.,
            effective_m: 2.5,
        }),
    };
    settings.wall_height = false;
    let input = Input {
        method: Method::Ndm,
        groups: vec![
            Group {
                id: 2,
                displays: vec![0],
                h: 200.,
                settings,
                wall: None,
            },
            g,
        ],
        cases: BTreeMap::from([(
            5,
            vec![
                Forces::default(),
                Forces {
                    n: [0., -120., 10.],
                    m: [2., 60., 1.],
                },
            ],
        )]),
        combinations: vec![Combination {
            id: 1,
            design: vec![(5, 1.)],
            design_long: vec![(5, 1.)],
            normative: vec![(5, 1. / 1.1)],
            normative_long: vec![(5, 1. / 1.1)],
        }],
        display_count: 2,
        nonlinear_offset: None,
        second_order: Some(false),
    };
    let mut invalid = input.clone();
    invalid.groups[1].settings.wall_height = false;
    assert!(invalid.section(1).err().unwrap().contains("wall_height"));
    let (shell, demands) = input.section(1).unwrap();
    let out = run(input, Default::default(), Default::default()).unwrap();
    assert!(out.errors.is_empty(), "{:?}", out.errors);
    let c = &out.cells[1];
    assert_eq!(c.areas, shell.design(&demands).unwrap().areas);
    assert!(c.areas[2] > c.strength_areas.unwrap()[2]);
    let v = shell.check(&demands, c.areas).unwrap();
    assert!(v.passed());
    let iy = 1e-4 * (c.areas[2] * 0.065_f64.powi(2) + c.areas[3] * 0.075_f64.powi(2));
    let d = 30_000_000. * 0.15 / (2. * 1.8) * (0.22_f64.powi(3) / 12. - iy) + 140_000_000. * iy;
    let ncr = std::f64::consts::PI.powi(2) * d / 2.5_f64.powi(2);
    assert!((v.wall_effects[0].my_kn_m_per_m - 60. / (1. - 120. / ncr)).abs() < 1e-6);
    assert!((v.cracks.unwrap().crack_long - c.crack_long).abs() < 1e-8);
}

#[test]
fn accidental_eccentricity_is_explicit_for_both_moment_signs() {
    for (mode, m0) in [
        (WallEccentricity::Minimum, 10.),
        (WallEccentricity::Add, 16.),
        (WallEccentricity::Included, 6.),
    ] {
        let mut s = wall();
        s.settings.wall_eccentricity = mode;
        for sign in [-1., 1.] {
            let d = load(1000., sign * 6.);
            let both = mode != WallEccentricity::Included;
            let expected = |direction: f64| {
                if mode == WallEccentricity::Add {
                    sign * 6. + direction * 10.
                } else {
                    direction * m0
                }
            };
            let primary = if both { 1. } else { sign };
            for geometric in [false, true] {
                s.second_order = geometric;
                let v = s.strip(d, [10.; 4], std::f64::consts::FRAC_PI_2).unwrap();
                if geometric {
                    assert!(v.wall_effects.is_empty());
                    assert!((v.design[1] - expected(primary)).abs() < 1e-10);
                    assert_eq!(v.design_reverse.is_some(), both);
                    if both {
                        assert!((v.design_reverse.unwrap()[1] - expected(-1.)).abs() < 1e-10);
                    }
                } else {
                    assert_eq!(v.wall_effects.len(), if both { 4 } else { 2 });
                    for e in v.wall_effects {
                        let sign = if e.reverse { -1. } else { primary };
                        assert!((e.m0_kn_m_per_m - expected(sign)).abs() < 1e-10);
                        assert!(e.eta > 1.);
                        assert!((e.my_kn_m_per_m - expected(sign) * e.eta).abs() < 1e-9);
                    }
                }
                assert!((v.normative[1] - sign * 6.).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn offset_and_geometric_order_are_independent() {
    let w = wall();
    let mut input = Input {
        method: Method::Ndm,
        groups: vec![Group {
            id: 1,
            displays: vec![0],
            h: w.thickness_mm,
            settings: w.settings,
            wall: w.wall,
        }],
        cases: BTreeMap::from([(1, vec![load(400., 20.).design])]),
        combinations: vec![Combination {
            id: 1,
            design: vec![(1, 0.5)],
            design_long: vec![(1, 0.5)],
            normative: vec![(1, 0.5)],
            normative_long: vec![(1, 0.5)],
        }],
        display_count: 1,
        nonlinear_offset: None,
        second_order: None,
    };
    for offset in [false, true] {
        input.nonlinear_offset = offset.then(|| vec![load(100., 6.).design]);
        for mode in [None, Some(false), Some(true)] {
            input.second_order = mode;
            let (s, d) = input.section(0).unwrap();
            assert_eq!(s.second_order, mode.unwrap_or(offset));
            assert_eq!(d[0].design.m[1], if offset { 13. } else { 10. });
            let strip = s
                .strip(d[0], [10.; 4], std::f64::consts::FRAC_PI_2)
                .unwrap();
            assert_eq!(strip.wall_effects.is_empty(), s.second_order);
            if s.second_order {
                assert!((strip.design[1] - d[0].design.m[1]).abs() < 1e-9);
            } else {
                assert!(strip.design[1] > d[0].design.m[1]);
            }
            let r = run(input.clone(), Default::default(), Default::default()).unwrap();
            assert!(r.errors.is_empty(), "{:?}", r.errors);
            assert_eq!(r.cells[0].areas, s.design(&d).unwrap().areas);
        }
    }
}
