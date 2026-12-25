use super::*;

// Контроль в обход адаптивного поиска. Обе проверки используют реальные ряды.
fn assert_dense(shell: &Shell, design: &[Demand], service_load: &[Demand], rows: &RowLayout) {
    let (g, raw) = prepare(shell, rows, design).unwrap();
    let (cases, _) = actions(&g, &raw, rows).unwrap();
    assert!(shell
        .wood_limit(design, rows, WoodRule::Variable)
        .unwrap()
        .is_none_or(|v| v.passed()));
    let angles: Vec<_> = (0..1800).map(|k| (k as f64 / 10.).to_radians()).collect();
    for (_, f, duration) in nonzero_strength(&cases) {
        for a in angles.iter().copied().chain(f.principal_angles()) {
            let strip = StripRows::new(rows, g.h, a, g.settings.diameter_mm);
            let mut section = strip.section(&g, false);
            duration.apply(&mut section, g.settings.concrete_factors);
            assert!(
                section
                    .row_equilibrium(f.angle(a), &strip.bars, false, None)
                    .is_some(),
                "Угол {}°",
                a.to_degrees()
            );
        }
    }
    if !service_load.is_empty() {
        let (g, raw) = prepare(shell, rows, service_load).unwrap();
        let (cases, _) = actions(&g, &raw, rows).unwrap();
        let report = service(&g, &cases, rows, &angles, false, CrackLaw::FullTension).unwrap();
        assert!(report.utilization <= 1., "{report:?}");
    }
}

fn fixture(id: u32, swap: bool) -> (Shell, [Demand; 2], RowLayout, [Option<Background>; 4]) {
    let (mut n, mut m, cap) = match id {
        708 => (
            [368.06417282670736, 343.58500284841284, 148.26806526631117],
            [10.137383127352223, -8.352081332821399, -1.2168786558322608],
            [20., 8., 11., 16.],
        ),
        1488 => (
            [292.4175442568958, 399.9713817774318, 139.6624548267573],
            [1.8629924398846924, -13.43574418546632, 2.8570467606186867],
            [21., 8., 11., 21.],
        ),
        _ => unreachable!(),
    };
    if swap {
        n.swap(0, 1);
        m.swap(0, 1);
    }
    let shell = Shell::plate(
        200.,
        Settings {
            minimum_percent: 0.4,
            acrcl: 0.15,
            acrcsh: 0.22,
            ..Default::default()
        },
    );
    let lim = std::array::from_fn(|i| {
        let j = if swap { i ^ 2 } else { i };
        vec![BarRow {
            cover_mm: if j < 2 { 30. } else { 58. },
            area_cm2: cap[j],
            diameter_mm: Some(if j % 2 == 0 { 32. } else { 28. }),
        }]
    });
    let b = [Some(Background {
        area_cm2: 8.,
        diameter_mm: 8.,
    }); 4];
    let load = |a: f64| Forces {
        n: n.map(|x| x * a),
        m: m.map(|x| x * a),
    };
    let z = Forces::default();
    let d = [
        Demand {
            id: 1,
            design: load(1.2),
            design_long: load(1.),
            normative: z,
            normative_long: z,
        },
        Demand {
            id: 2,
            design: z,
            design_long: z,
            normative: load(1.),
            normative_long: load(0.9),
        },
    ];
    (shell, d, lim, b)
}

#[test]
fn capped_groups_and_diameter_jump() {
    for id in [708, 1488] {
        for swap in [false, true] {
            let (shell, d, lim, b) = fixture(id, swap);
            let index = |i: usize| if swap { i ^ 2 } else { i };
            let mut full = lim.clone();
            full[index(1)][0].diameter_mm = Some(8.);
            let width = |r: &RowLayout| shell.check_rows(&d, r).unwrap().cracks.unwrap().crack_long;
            assert!(width(&full) > 0.15);
            let mut witness = full.clone();
            witness[index(2)][0].area_cm2 = 8.;
            witness[index(2)][0].diameter_mm = Some(8.);
            assert!(shell.check_rows(&d, &witness).unwrap().passed());
            let res = shell.design_rows_with_background(&d, &lim, b).unwrap();
            Shell::require_strength_rows(&res.strength, &res.rows).unwrap();
            for (r, limit) in res.rows.iter().zip(&lim) {
                assert_eq!(r.len(), 1);
                assert!(r[0].area_cm2 <= limit[0].area_cm2);
            }
            assert_eq!(res.rows[index(1)][0].area_cm2, 8.);
            assert_eq!(res.rows[index(1)][0].diameter_mm, Some(8.));
            assert!(shell.check_rows(&d, &res.rows).unwrap().passed());
            assert_dense(&shell, &d[..1], &d[1..], &res.rows);
        }
    }
}

#[test]
fn interior_solution_when_cap_changes_peak() {
    let (mut shell, d, lim, b) = fixture(708, false);
    shell.settings.acrcl = 0.149;
    let mut at_limit = lim.clone();
    for i in [1, 2] {
        at_limit[i][0].area_cm2 = 8.;
        at_limit[i][0].diameter_mm = Some(8.);
    }
    assert!(!shell.check_rows(&d, &at_limit).unwrap().passed());
    let result = shell.design_rows_with_background(&d, &lim, b).unwrap();
    assert!(result.rows[0][0].area_cm2 < lim[0][0].area_cm2);
    assert!(shell.check_rows(&d, &result.rows).unwrap().passed());
    Shell::require_strength_rows(&result.strength, &result.rows).unwrap();
}

#[test]
fn no_room_cannot_mask_failed_cracks() {
    let (shell, d, lim, b) = fixture(708, false);
    let base = shell
        .design_rows_with_background(&d[..1], &lim, b)
        .unwrap()
        .rows;
    assert!(!shell.check_rows(&d, &base).unwrap().passed());
    let err = shell.design_rows_with_background(&d, &base, b).unwrap_err();
    assert!(
        err.contains("Не удалось подтвердить прочность и раскрытие"),
        "{err}"
    );
}

#[test]
fn mirrored_crack_descent_keeps_the_cheaper_branch() {
    for (step, cap) in [(5, 15.64), (7, 15.80), (8, 15.89), (9, 15.60), (10, 15.68)] {
        let solve = |flip| {
            let (mut shell, d, lim, b) = fixture(708, flip);
            shell.settings.acrcl = (1500 + step) as f64 / 10000.;
            let r = shell.design_rows_with_background(&d, &lim, b).unwrap();
            assert!(shell.check_rows(&d, &r.rows).unwrap().passed());
            Shell::require_strength_rows(&r.strength, &r.rows).unwrap();
            r
        };
        let a = solve(false);
        let mut b = solve(true);
        assert!(a.verification.areas[3] <= cap + 1e-10);
        b.strength.rotate_left(2);
        b.rows.rotate_left(2);
        b.verification.areas.rotate_left(2);
        assert_eq!(a.strength, b.strength);
        assert_eq!(a.rows, b.rows);
        assert_eq!(a.verification.areas, b.verification.areas);
        let (x, y) = (
            a.verification.cracks.unwrap(),
            b.verification.cracks.unwrap(),
        );
        assert_eq!(x.crack_long, y.crack_long);
        assert_eq!(x.crack_short, y.crack_short);
        let (u, v) = (x.critical.unwrap(), y.critical.unwrap());
        assert_eq!(u.combination, v.combination);
        assert!((u.angle_rad + v.angle_rad).cos().abs() < 1e-12);
    }
}

#[test]
fn equal_covers_use_loads_to_order_all_four_methods() {
    for method in [
        DesignMethod::Classic,
        DesignMethod::Variable,
        DesignMethod::Angular,
        DesignMethod::Combined,
    ] {
        let solve = |flip| {
            let (shell, mut d, _, _) = fixture(708, flip);
            let limits = std::array::from_fn(|_| {
                vec![BarRow {
                    cover_mm: 30.,
                    area_cm2: 60.,
                    diameter_mm: None,
                }]
            });
            d[0].design.n = [120., 120., 55.];
            d[0].design.m = if flip {
                [-18., 25., 13.]
            } else {
                [25., -18., 13.]
            };
            shell
                .design_rows_with_method(&d[..1], &limits, [None; 4], method)
                .unwrap()
        };
        let a = solve(false);
        let mut b = solve(true);
        b.rows.rotate_left(2);
        assert_eq!(a.rows, b.rows, "{method:?}");
    }
}

#[test]
fn identical_axes_are_rechecked_after_rounding() {
    let (shell, mut ds, _, _) = fixture(708, false);
    let lim = std::array::from_fn(|_| {
        vec![BarRow {
            cover_mm: 30.,
            area_cm2: 60.,
            diameter_mm: None,
        }]
    });
    for n in [0., 300., 500.] {
        for m in [0., 20., 40.] {
            for xy in [0., 10., 25.] {
                ds[0].design = Forces {
                    n: [n, n, 45.],
                    m: [m, m, xy],
                };
                ds[0].design_long = Forces::default();
                let r = shell.design_rows(&ds[..1], &lim).unwrap();
                assert_eq!(r.strength[..2], r.strength[2..]);
                assert_eq!(r.rows[..2], r.rows[2..]);
                assert_dense(&shell, &ds[..1], &[], &r.rows);
            }
        }
    }
}

#[test]
fn different_backgrounds_reflect_with_their_own_axis() {
    let solve = |flip| {
        let (shell, d, _, mut b) = fixture(708, flip);
        let limits = std::array::from_fn(|_| {
            vec![BarRow {
                cover_mm: 30.,
                area_cm2: 60.,
                diameter_mm: Some(20.),
            }]
        });
        b[if flip { 2 } else { 0 }] = Some(Background {
            area_cm2: 12.,
            diameter_mm: 12.,
        });
        let r = shell.design_rows_with_background(&d, &limits, b).unwrap();
        assert!(shell.check_rows(&d, &r.rows).unwrap().passed());
        r
    };
    let a = solve(false);
    let mut b = solve(true);
    b.strength.rotate_left(2);
    b.rows.rotate_left(2);
    assert_eq!(a.strength, b.strength);
    assert_eq!(a.rows, b.rows);
}
