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
            minimum_percent: 0.1,
            maximum_percent: Some(0.125),
            wall_eccentricity: WallEccentricity::Included,
            ..Settings::default()
        },
        6.,
        6.,
    )
}

fn compression(n: f64) -> Demand {
    Demand {
        id: 1,
        design: Forces {
            n: [0., -n, 0.],
            m: [0.; 3],
        },
        design_long: Forces::default(),
        normative: Forces::default(),
        normative_long: Forces::default(),
    }
}

fn rows(areas: [f64; 4]) -> RowLayout {
    areas.map(|area_cm2| {
        vec![BarRow {
            area_cm2,
            cover_mm: 35.,
            diameter_mm: Some(12.),
        }]
    })
}

#[test]
fn wall_tries_available_vertical_area_before_refusing() {
    let shell = wall();
    let d = [compression(1895.)];
    let limits = rows([2.5; 4]);
    let initial = shell.check(&d, [2.; 4]).err().unwrap();
    assert!(initial.contains("Ncr"), "{initial}");
    assert!(shell.check(&d, [2.5; 4]).unwrap().passed());
    assert!(shell
        .check_layered_strength_rows(&d, &limits)
        .unwrap()
        .is_none());
    let solution = layered::design(shell, &d, &limits, [None; 4]).unwrap();
    for layout in [&solution.strength, &solution.rows] {
        assert!(shell
            .check_layered_strength_rows(&d, layout)
            .unwrap()
            .is_none());
        assert!(layout
            .iter()
            .all(|g| g.len() == 1 && (2.0..=2.5).contains(&g[0].area_cm2)));
    }
}

#[test]
fn wall_reports_instability_at_the_actual_limit() {
    let shell = wall();
    let d = [compression(2000.)];
    let limits = rows([2.5; 4]);
    let at_limit = shell
        .check_layered_strength_rows(&d, &limits)
        .err()
        .unwrap();
    assert!(at_limit.contains("Ncr"), "{at_limit}");
    let failure = layered::design(shell, &d, &limits, [None; 4])
        .err()
        .unwrap();
    assert_eq!(failure, at_limit);
}

#[test]
fn wall_can_use_remaining_capacity_on_one_face_only() {
    let mut shell = wall();
    shell.settings.maximum_percent = None;
    let d = [compression(1895.)];
    for (low, high) in [(2., 2.5), (2.5, 2.)] {
        let limits = rows([2., 2., low, high]);
        assert!(shell
            .check_layered_strength_rows(&d, &limits)
            .unwrap()
            .is_none());
        let solution = layered::design(shell, &d, &limits, [None; 4]).unwrap();
        assert!(shell
            .check_layered_strength_rows(&d, &solution.rows)
            .unwrap()
            .is_none());
        for (r, cap) in solution.rows.iter().zip(&limits) {
            assert!((2.0..=cap[0].area_cm2).contains(&r[0].area_cm2));
        }
    }
}
