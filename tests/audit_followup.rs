use rconcrete_rc_shell::*;

fn settings() -> Settings {
    Settings {
        astx: 35.,
        asby: 55.,
        asty: 55.,
        diameter_mm: 8.,
        ..Settings::default()
    }
}
fn layout(a: f64) -> RowLayout {
    [35., 35., 55., 55.].map(|cover_mm| {
        vec![BarRow {
            cover_mm,
            area_cm2: a,
            diameter_mm: Some(8.),
        }]
    })
}
fn empty() -> Demand {
    let z = Forces::default();
    Demand {
        id: 17,
        design: z,
        design_long: z,
        normative: z,
        normative_long: z,
    }
}

#[test]
fn membrane_3300008_recovers_original_six_resultants() {
    let t = settings();
    // audit_solver/genl.py, зерно 33, i=8
    let r = [
        (25., 5.23598775598299, 10.),
        (34., 2.0106192982974678, 8.),
        (49., 2.5132741228718345, 8.),
        (40., 2.5132741228718345, 8.),
    ]
    .map(|(cover_mm, area_cm2, d)| {
        vec![BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: Some(d),
        }]
    });
    let sec =
        layered::Section::new(&Shell::plate(200., Settings { concrete: 5, ..t }), &r).unwrap();
    let f = Forces {
        n: [-13.28417311866374, 88.01471433832413, 10.3037368648085],
        m: [
            -0.03777324360126948,
            0.0473729406195774,
            0.04832556570493084,
        ],
    };
    for k in [0.5, 0.9, 1., 1.1, 1.5, 2.] {
        let p = Forces {
            n: f.n.map(|x| x * k),
            m: f.m.map(|x| x * k),
        };
        let s = sec
            .strength(p, false)
            .unwrap_or_else(|e| panic!("k={k}: {e}"));
        assert!(s.passed());
        let v = sec.resultants(s.q, layered::Stage::Design);
        for j in 0..3 {
            assert!((v.n[j] - p.n[j]).abs() < 5e-8);
            assert!((v.m[j] - p.m[j]).abs() < 5e-9);
        }
    }
}

#[test]
fn service_plateau_does_not_hide_row_strain() {
    let s = Shell::plate(200., settings());
    let mut d = empty();
    for m in [52., 72., 73., 74., 75.] {
        d.normative.m[0] = m;
        let v = s.check(&[d], [10.; 4]).unwrap();
        let cr = v.cracks.as_ref().unwrap();
        assert!(cr.crack_short < 0.4 && cr.utilization < 1.);
        assert_eq!(cr.overstress(), m >= 73., "{m} {cr:?}");
        assert_eq!(v.passed(), m < 73.);
        let ls = layered::Section::new(&s, &layout(10.))
            .unwrap()
            .check(d)
            .unwrap();
        assert_eq!(ls.service.overstress, cr.overstress());
    }
    let mut long = empty();
    long.id = 18;
    long.normative_long = d.normative;
    let v = s.check(&[empty(), long], [10.; 4]).unwrap();
    let c = v.cracks.unwrap();
    assert!(c.overstress());
    assert_eq!(c.critical.unwrap().combination, 18);
    let s = Shell::plate(
        200.,
        Settings {
            minimum_percent: 0.5,
            ..settings()
        },
    );
    let picked = s.design(&[d]).unwrap();
    assert!(picked.areas[0] > 10. && picked.service_verified);
    assert!(s.check(&[d], picked.areas).unwrap().passed());
}

#[test]
fn mxy_switch_keeps_uls_membrane_and_walls() {
    let t = settings();
    let p = Shell::plate(200., t);
    let mut d = empty();
    d.design.m[2] = 32.;
    d.design_long.m[2] = -18.;
    d.normative.m = [29., 0., 22.];
    d.normative.n[2] = 18.;
    d.normative_long.m = [25., 0., 14.];
    d.normative_long.n[2] = 9.;
    let mut clean = d;
    clean.normative.m[2] = 0.;
    clean.normative_long.m[2] = 0.;
    let raw = Shell::plate(200., settings());
    let filtered = p.without_plate_crack_mxy(d);
    let s = p
        .strip(filtered, [10.; 4], std::f64::consts::FRAC_PI_4)
        .unwrap();
    for (x, y) in s
        .design
        .into_iter()
        .chain(s.design_long)
        .chain(s.normative)
        .chain(s.normative_long)
        .zip([0., 32., 0., -18., 18., 14.5, 9., 12.5])
    {
        assert!((x - y).abs() < 1e-10, "{x} != {y}");
    }
    let rows = layout(10.);
    let widths = |p: Shell, d| {
        let a = p.check_rows(&[d], &rows).unwrap().cracks.unwrap();
        let b = layered::Section::new(
            &Shell {
                second_order: true,
                ..p
            },
            &rows,
        )
        .unwrap()
        .check(d)
        .unwrap()
        .service;
        [a.crack_short, a.crack_long, b.short_mm, b.long_mm]
    };
    assert_eq!(widths(p, filtered), widths(raw, clean));
    assert_ne!(widths(raw, d), widths(raw, clean));
    let wall = Shell::wall(200., t, 3., 3.);
    assert_eq!(
        widths(wall, wall.without_plate_crack_mxy(d)),
        widths(raw, d)
    );
    assert_eq!(
        p.design(&[filtered]).unwrap().areas,
        raw.design(&[clean]).unwrap().areas
    );
    let lay = |s, x| {
        layered::design(s, &[x], &layout(80.), [None; 4])
            .unwrap()
            .rows
            .map(|g| g[0].area_cm2)
    };
    assert_eq!(lay(p, filtered), lay(raw, clean));
    d.normative.m[2] = f64::NAN;
    let d = p.without_plate_crack_mxy(d);
    assert!(p.check(&[d], [10.; 4]).is_err());
    assert!(layered::Section::new(&p, &rows).unwrap().check(d).is_err());
}
#[test]
fn missing_or_null_maximum_is_five_percent_per_group() {
    for txt in ["{}", r#"{"maximum_percent":null}"#] {
        let t: Settings = serde_json::from_str(txt).unwrap();
        let s = Shell::plate(200., t);
        for a in [100., 100.01] {
            assert_eq!(
                s.check(&[empty()], [a; 4]).unwrap().within_area_limits,
                a == 100.
            );
            assert_eq!(
                layered::Section::new(&s, &layout(a))
                    .unwrap()
                    .check(empty())
                    .unwrap()
                    .within_area_limits,
                a == 100.
            );
        }
    }
    let t: Settings = serde_json::from_str(r#"{"maximum_percent":6.0}"#).unwrap();
    assert!(
        Shell::plate(200., t)
            .check(&[empty()], [110.; 4])
            .unwrap()
            .within_area_limits
    );
}

#[test]
fn same_action_combined_shear_bound_and_warnings() {
    let s = Shell::plate(200., Settings::default());
    let mut d = empty();
    d.design.n[2] = 870.;
    d.design.m[2] = -50.;
    let v = s.check(&[d], [20.; 4]).unwrap();
    let f = v.concrete_shear_failure().unwrap();
    assert!(!v.passed() && !f.sustained);
    assert_eq!(s.check_concrete_shear(&[d]).unwrap(), Some(f));
    let mut invalid = d;
    invalid.design.n[2] = f64::NAN;
    assert!(s.check_concrete_shear(&[invalid]).is_err());
    assert_eq!((f.id, f.n_limit, f.m_limit), (17, 1450., 72.5));
    for method in [
        DesignMethod::Classic,
        DesignMethod::Variable,
        DesignMethod::Angular,
        DesignMethod::Combined,
    ] {
        assert!(s
            .design_with_method(&[d], method)
            .unwrap_err()
            .contains("Nxy"));
    }
    // Не объединять крайние значения D и DL.
    d.design.m[2] = 0.;
    // Порог предупреждения DL равен 52,2, раздельный предел равен 65,25.
    d.design_long.m[2] = -55.;
    let v = s.check(&[d], [20.; 4]).unwrap();
    assert!(v.concrete_shear_failure().is_none());
    assert!(v.warnings.iter().any(|w| matches!(
        w,
        Review::Torsion {
            sustained: true,
            ..
        }
    )));
    d.design_long.n[2] = 870.;
    let f = s
        .check(&[d], [20.; 4])
        .unwrap()
        .concrete_shear_failure()
        .unwrap();
    assert!(f.sustained && (f.n_limit - 1305.).abs() < 1e-8);
    d.design_long = Forces::default();
    for (n, m) in [(1450., 0.), (0., -72.5), (-870., 46.4)] {
        d.design.n[2] = n;
        d.design.m[2] = m;
        assert!(s
            .check(&[d], [20.; 4])
            .unwrap()
            .concrete_shear_failure()
            .is_none());
        d.design.m[2] += if m >= 0. { 0.001 } else { -0.001 };
        assert!(s
            .check(&[d], [20.; 4])
            .unwrap()
            .concrete_shear_failure()
            .is_some());
    }
}

#[test]
fn transverse_row_uses_full_width_at_actual_depth() {
    let mut d = empty();
    d.design.m[1] = 45.;
    d.normative = d.design;

    let mut results = vec![];
    for p in [35., 45.] {
        let t = Settings {
            concrete: 3,
            asbx: p,
            acrcl: 0.2,
            acrcsh: 0.3,
            ..Settings::default()
        };
        let s = Shell::plate(200., t);
        let r = [p, t.astx, t.asby, t.asty].map(|cover_mm| {
            vec![BarRow {
                cover_mm,
                area_cm2: 7.,
                diameter_mm: None,
            }]
        });
        let v = s.check_rows(&[d], &r).unwrap().cracks.unwrap();
        let dense = s.dense_widths(&[d], &r).unwrap();
        let a = s.design(&[d]).unwrap().areas;
        assert!((dense[1] - v.crack_short).abs() < 1e-6);
        assert!(s.check(&[d], a).unwrap().passed());
        results.push((v.crack_short, a[2]));
    }
    let delta = (results[0].0 - results[1].0).abs();
    assert!(delta > 0.01);
}
