use rconcrete_rc_shell::*;

#[test]
fn narrow_crack_triggers_top_up_even_between_integer_angles() {
    let section = Shell::plate(
        200.,
        Settings {
            asbx: 40.,
            astx: 40.,
            asby: 40.,
            asty: 40.,
            minimum_percent: 0.225,
            acrcl: 0.1,
            ..Settings::default()
        },
    );
    for n in [
        [326.5516000756353, 20.093399924364697, 5.350878083169205],
        [326.59165052518847, 20.02334947481155, 2.675584799883842],
    ] {
        let f = Forces { n, m: [0.; 3] };
        let u = Forces {
            n: n.map(|v| 1.1 * v),
            m: [0.; 3],
        };
        let d = [Demand {
            id: 3,
            design: u,
            design_long: u,
            normative: f,
            normative_long: f,
        }];
        let before = section.check(&d, [4.5; 4]).unwrap();
        assert!(before.cracks.unwrap().crack_long > 0.12);
        let cell = section.design(&d).unwrap();
        assert!(cell.areas.iter().any(|a| *a > 4.5));
        assert!(section.check(&d, cell.areas).unwrap().passed());
    }
}

#[test]
fn explicit_covers_exact_cap_and_large_layouts() {
    let bar = |cover_mm, area_cm2| BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: None,
    };
    let zero = Forces::default();
    let mut d = [Demand {
        id: 1,
        design: zero,
        design_long: zero,
        normative: zero,
        normative_long: zero,
    }];
    let single: RowLayout = std::array::from_fn(|_| vec![bar(20., 2.005)]);
    let fixed = Shell::plate(
        200.,
        Settings {
            maximum_percent: Some(0.1),
            ..Default::default()
        },
    );
    let q = fixed.design_rows(&d, &single).unwrap();
    assert_eq!(q.verification.areas, [2.; 4]);
    assert!(Shell::plate(80., Settings::default())
        .design_rows(&d, &single)
        .unwrap()
        .verification
        .passed());
    let many: RowLayout = std::array::from_fn(|i| {
        if i < 2 {
            vec![
                bar(15., 0.45),
                bar(30., 0.45),
                bar(45., 0.45),
                bar(60., 0.45),
                bar(75., 20.),
            ]
        } else {
            vec![bar(30., 20.)]
        }
    });
    d[0].design.n[0] = 350.;
    let q = Shell::plate(200., Settings::default())
        .design_rows(&d, &many)
        .unwrap();
    assert!(q.verification.passed());
    assert_eq!(q.rows[0].len(), 5);
}

#[test]
fn batch_rejects_mixed_actions_and_marks_unavailable_areas() {
    let force = Forces {
        n: [500., 0., 0.],
        m: [0.; 3],
    };
    let mut input = Input {
        method: Method::Ndm,
        groups: vec![Group {
            id: 1,
            displays: vec![0, 1],
            h: 200.,
            settings: Settings {
                maximum_percent: Some(0.1),
                ..Default::default()
            },
            wall: None,
        }],
        cases: std::collections::BTreeMap::from([(1, vec![Forces::default(), force])]),
        combinations: vec![Combination {
            id: 1,
            design: vec![],
            design_long: vec![],
            normative: vec![(1, 1.)],
            normative_long: vec![],
        }],
        display_count: 2,
        nonlinear_offset: None,
        second_order: Some(false),
    };
    assert!(input.section(0).is_err());
    input.groups[0].displays.reverse();
    assert!(input.section(0).is_err());
    input.cases.get_mut(&1).unwrap()[0] = force;
    let out = run(input, Default::default(), Default::default()).unwrap();
    assert!(!out.cells[0].service_verified);
    assert_eq!(out.value_for(26, 0, AreaView::Strength), 2.);
    assert!(out.value_for(26, 0, AreaView::CrackIncrement).is_nan());
    assert!(out.value_for(26, 0, AreaView::Total).is_nan());
}

fn loads() -> [Demand; 1] {
    let full = Forces {
        n: [30., -70., 25.],
        m: [55., -19., 12.],
    };
    let sustained = Forces {
        n: [12., -21., 5.],
        m: [31., -9., 5.],
    };
    [Demand {
        id: 41,
        design: full,
        design_long: sustained,
        normative: full,
        normative_long: sustained,
    }]
}
#[test]
fn public_default_and_separate_methods() {
    let s = Shell::plate(240., Settings::default());
    let d = loads();
    let default_result = s.design(&d).unwrap();
    assert_eq!(DesignMethod::default(), DesignMethod::Combined);
    for method in [
        DesignMethod::Combined,
        DesignMethod::Classic,
        DesignMethod::Variable,
        DesignMethod::Angular,
    ] {
        let cell = s.design_with_method(&d, method).unwrap();
        assert!(cell.verified && cell.service_verified);
        assert!(cell
            .areas
            .iter()
            .zip(cell.strength_areas.unwrap())
            .all(|(&x, y)| x >= y - 1e-10));
        if method == DesignMethod::Combined {
            assert_eq!(cell.areas, default_result.areas);
            assert!(s.check(&d, cell.areas).unwrap().passed());
        }
    }
}

#[test]
fn keep_fractional_background_and_bound_each_row() {
    let s = Shell::plate(300., Settings::default());
    let bg = Background {
        area_cm2: std::f64::consts::PI * 4.,
        diameter_mm: 20.,
    };
    let rows: RowLayout = std::array::from_fn(|_| {
        vec![
            BarRow {
                cover_mm: 45.,
                area_cm2: 15.,
                diameter_mm: Some(25.),
            },
            BarRow {
                cover_mm: 85.,
                area_cm2: f64::INFINITY,
                diameter_mm: Some(25.),
            },
        ]
    });
    let mut d = loads();
    d[0].design = Forces::default();
    d[0].design_long = Forces::default();
    d[0].normative = Forces {
        n: [0.; 3],
        m: [230., 0., 0.],
    };
    let design = s
        .design_rows_with_background(&d, &rows, [Some(bg); 4])
        .unwrap();
    assert!(design.verification.passed());
    for layer in &design.strength {
        assert_eq!(layer[0].diameter_mm, Some(20.));
        assert_eq!(layer[0].area_cm2, bg.area_cm2);
    }
    assert_eq!(design.rows[0][0].area_cm2, 15.);
    assert!(design.rows[0][1].area_cm2 > 0.);
    for (a, b) in design.strength.iter().zip(design.rows.iter()) {
        for (x, y) in a.iter().zip(b) {
            assert!(y.area_cm2 >= x.area_cm2);
        }
    }
    let mut limited = rows.clone();
    for layer in &mut limited {
        layer.truncate(1);
    }
    assert!(s
        .design_rows_with_background(&d, &limited, [Some(bg); 4])
        .is_err());
}

// A narrow peak can lie between two samples with the same crack state.
#[test]
fn narrow_peaks_in_fixed_checks() {
    let section = Shell::plate(
        200.,
        Settings {
            asbx: 40.,
            astx: 40.,
            asby: 40.,
            asty: 40.,
            acrcl: 0.1,
            ..Settings::default()
        },
    );
    let check = |n, area, uls| {
        let f = Forces { n, m: [0.; 3] };
        let zero = Forces::default();
        let service = if uls { zero } else { f };
        let d = [Demand {
            id: 8,
            design: if uls { f } else { zero },
            design_long: zero,
            normative: service,
            normative_long: service,
        }];
        section.check(&d, [area; 4]).unwrap()
    };
    let a = check(
        [317.3294098860097, 20.090590113990274, 5.18990415462892],
        2.,
        false,
    );
    let b = check(
        [173.99749967088468, 173.5075003291153, 0.061085278638915545],
        2.,
        true,
    );
    let c = check(
        [324.70716203771025, 20.09283796228981, 5.318683297461148],
        4.,
        false,
    );
    assert!(
        !a.passed() && !b.passed() && !c.passed(),
        "{a:?} {b:?} {c:?}"
    );
    assert!(a.cracks.is_err());
    assert!(b.strength_failure.is_some());
    assert!(c.cracks.unwrap().crack_long > 0.1);
}
