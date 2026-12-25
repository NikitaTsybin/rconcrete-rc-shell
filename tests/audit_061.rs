use rconcrete_rc_shell::{layered::Section, *};
fn bar(a: f64, z: f64, d: f64) -> BarRow {
    BarRow {
        cover_mm: z,
        area_cm2: a,
        diameter_mm: Some(d),
    }
}
fn rows(a: f64, z: f64, d: f64) -> RowLayout {
    std::array::from_fn(|_| vec![bar(a, z, d)])
}
fn shell(h: f64) -> Shell {
    Shell::plate(
        h,
        Settings {
            concrete: 2,
            steel: 0,
            asbx: 35.,
            astx: 35.,
            asby: 35.,
            asty: 35.,
            ..Default::default()
        },
    )
}
fn load(n: f64, m: f64) -> Forces {
    Forces {
        n: [n, 0., 0.],
        m: [m, 0., 0.],
    }
}
fn demand() -> Demand {
    let z = Forces::default();
    Demand {
        id: 1,
        design: z,
        design_long: z,
        normative: z,
        normative_long: z,
    }
}
#[test]
fn compressed_row_diameter_does_not_change_opening() {
    let sh = shell(300.);
    let d = Demand {
        normative: load(-1500., 135.),
        ..demand()
    };
    let mut bars = rows(15., 35., 16.);
    bars[0] = vec![bar(25., 35., 12.), bar(15., 139., 12.)];
    let section = Section::new(&sh, &bars).unwrap();
    let service = section.service(d.normative, d.normative_long).unwrap();
    assert!(service.rows[0].full.sigma > 0. && service.rows[1].full.sigma < 0.);
    let width = |r: &RowLayout| sh.check_rows(&[d], r).unwrap().cracks.unwrap().crack_short;
    let original = width(&bars);
    assert!(original > 0.);
    bars[0][1].diameter_mm = Some(32.);
    assert_eq!(width(&bars), original);
    bars[0][0].diameter_mm = Some(32.);
    assert!(width(&bars) > original);
}

#[test]
fn same_depth_preserves_rows_and_matches_checks() {
    let sh = shell(200.);
    let mut lim = rows(20., 35., 16.);
    lim[0] = vec![bar(1., 35., 12.), bar(15., 35., 16.)];
    let d = [demand()];
    let a = layered::design(sh, &d, &lim, [None; 4]).unwrap();
    let b = sh.design_rows(&d, &lim).unwrap();
    for r in [a.rows, b.rows] {
        assert_eq!(r[0].len(), 2);
        assert_ne!(r[0][0].diameter_mm, r[0][1].diameter_mm);
        assert!(sh.check_rows(&d, &r).unwrap().passed());
        assert!(Section::new(&sh, &r).unwrap().check(d[0]).unwrap().passed());
    }
    for bad in [0., 34.] {
        lim[0][1].cover_mm = bad;
        assert!(sh.design_rows(&d, &lim).is_err());
        assert!(layered::design(sh, &d, &lim, [None; 4]).is_err());
    }
}

#[test]
fn shared_limit_is_per_face_and_direction_and_scales_with_thickness() {
    assert_eq!(Settings::default().maximum_percent, Some(5.));
    let legacy: Settings = serde_json::from_str("{}").unwrap();
    assert_eq!(legacy.maximum_percent, Some(5.));
    for (h, cap, max) in [
        (200., 100., None),
        (1100., 550., Some(5.)),
        (300., 30., Some(1.)),
    ] {
        let mut sh = shell(h);
        sh.settings.maximum_percent = max;
        for (extra, ok) in [(0., true), (0.01, false)] {
            let mut r = rows(15., 35., 16.);
            r[0][0].area_cm2 = cap + extra;
            let d = demand();
            assert_eq!(sh.check_rows(&[d], &r).unwrap().within_area_limits, ok);
            assert_eq!(
                Section::new(&sh, &r)
                    .unwrap()
                    .check(d)
                    .unwrap()
                    .within_area_limits,
                ok
            );
        }
    }
}

#[test]
fn only_service_loads_are_valid() {
    let sh = shell(300.);
    let r = rows(25., 35., 16.);
    let d = [Demand {
        normative: load(0., 15.),
        ..demand()
    }];
    let a = layered::design(sh, &d, &r, [None; 4]).unwrap();
    assert!(Section::new(&sh, &a.rows)
        .unwrap()
        .check(d[0])
        .unwrap()
        .passed());
}
