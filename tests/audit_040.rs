use rconcrete_rc_shell::*;

fn demands() -> [Demand; 1] {
    let zero = Forces::default();
    [Demand {
        id: 1,
        design: zero,
        design_long: zero,
        normative: zero,
        normative_long: zero,
    }]
}
fn settings() -> Settings {
    Settings {
        asbx: 20.,
        astx: 20.,
        asby: 20.,
        asty: 20.,
        ..Settings::default()
    }
}
fn row(cover_mm: f64, area_cm2: f64) -> BarRow {
    BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: Some(12.),
    }
}
fn limits() -> RowLayout {
    std::array::from_fn(|_| vec![row(20., 60.), row(38., f64::INFINITY)])
}
#[test]
fn thin_plate_capacity_is_not_steel_in_place() {
    let d = demands();
    for h in [79., 80., 81.] {
        let shell = Shell::plate(h, settings());
        assert!(shell.check(&d, [h / 100.; 4]).unwrap().passed());
        for method in [
            DesignMethod::Combined,
            DesignMethod::Classic,
            DesignMethod::Variable,
            DesignMethod::Angular,
        ] {
            let v = shell.design_with_method(&d, method).unwrap();
            assert_eq!(v.areas, [h / 100.; 4]);
        }
    }
}
#[test]
fn independent_limits_and_actual_occupancy() {
    let d = demands();
    let shell = Shell::plate(100., settings());
    for method in [
        DesignMethod::Combined,
        DesignMethod::Classic,
        DesignMethod::Variable,
        DesignMethod::Angular,
    ] {
        let v = shell
            .design_rows_with_method(&d, &limits(), [None; 4], method)
            .unwrap();
        assert!(v.rows.iter().all(|l| l.len() == 1 && l[0].area_cm2 == 1.));
        assert!(shell.check_rows(&d, &v.rows).unwrap().passed());
    }
    let mut bad = limits();
    bad[0][0].area_cm2 = f64::INFINITY;
    assert!(shell.design_rows(&d, &bad).is_err());
    for area in [250., 251.] {
        let actual = std::array::from_fn(|_| vec![row(20., area)]);
        assert!(shell.check_rows(&d, &actual).is_err());
        assert!(layered::Section::new(&shell, &actual).is_err());
    }
}
#[test]
fn concrete_diagram_in_both_durations() {
    let mut s = settings();
    for (i, &(_, rb, eb, ..)) in CONCRETE.iter().enumerate() {
        s.concrete = i;
        let bound = 0.002 * eb / (0.6 * rb);
        for long in [false, true] {
            for (factor, valid) in [
                (1., true),
                (bound * 0.999, true),
                (bound * 1.001, false),
                (f64::from_bits(1), false),
            ] {
                s.concrete_factors = ConcreteFactors::default();
                if long {
                    s.concrete_factors.gamma_b1_long = factor;
                } else {
                    s.concrete_factors.gamma_b1_short = factor;
                }
                assert_eq!(s.validate_source().is_ok(), valid);
                assert_eq!(s.validate(300.).is_ok(), valid);
            }
        }
    }
    s.concrete_factors = ConcreteFactors {
        additional_rb: 5.,
        ..Default::default()
    };
    let plate = Shell::plate(300., s);
    assert!(plate.check(&demands(), [3.; 4]).is_err());
    assert!(layered::design(plate, &demands(), &limits(), [None; 4]).is_err());
    s.concrete = usize::MAX;
    assert!(s.validate(300.).is_err());
}
#[test]
fn layered_uses_supplied_row_covers() {
    let mut lim = limits();
    let shell = Shell::plate(80., Settings::default());
    for config in [settings(), shell.settings] {
        let result =
            layered::design(Shell::plate(80., config), &demands(), &lim, [None; 4]).unwrap();
        assert!(result
            .rows
            .iter()
            .all(|r| r[0].cover_mm == 20. && (r[0].area_cm2 - 0.8).abs() < 1e-10));
        assert!(layered::Section::new(&shell, &result.rows)
            .unwrap()
            .check(demands()[0])
            .unwrap()
            .passed());
    }
    lim[2][1].cover_mm = 40.;
    assert!(layered::design(shell, &demands(), &lim, [None; 4]).is_err());
    lim[0].clear();
    assert!(layered::design(shell, &demands(), &lim, [None; 4]).is_err());
}

#[test]
fn wall_stability_uses_vertical_rows_from_limits() {
    let mut d = demands();
    d[0].design.n[1] = -1800.;
    d[0].design.m[1] = 65.;
    let lim = std::array::from_fn(|i| vec![row([30., 45., 55., 60.][i], 100.)]);
    let matched = Settings {
        asbx: 30.,
        astx: 45.,
        asby: 55.,
        asty: 60.,
        ..settings()
    };
    let calculate = |cfg, limits: &RowLayout| {
        layered::design(Shell::wall(300., cfg, 4.25, 3.4), &d, limits, [None; 4])
    };
    let expected = calculate(matched, &lim).unwrap();
    let actual = calculate(settings(), &lim).unwrap();
    for i in 0..4 {
        assert_eq!(expected.rows[i][0].area_cm2, actual.rows[i][0].area_cm2);
    }
    let mut two = lim;
    two[2].push(row(90., 100.));
    assert!(calculate(matched, &two).is_err());
}
