use rconcrete_rc_shell::{BarRow, Demand, Forces, RowLayout, Settings, Shell};
fn width(moment: f64, flip: bool) -> f64 {
    let s = Shell::plate(
        200.,
        Settings {
            concrete: 2,
            steel: 0,
            asbx: 20.,
            astx: 20.,
            asby: 20.,
            asty: 20.,
            acrcl: 0.2,
            acrcsh: 0.2,
            ..Default::default()
        },
    );
    let rows: RowLayout = std::array::from_fn(|i| {
        vec![BarRow {
            area_cm2: 20.,
            cover_mm: 20.,
            diameter_mm: Some(if (i % 2 == 0) ^ flip { 12. } else { 6. }),
        }]
    });
    let load = Forces {
        n: [1200., 1200., 0.],
        m: [moment, moment, 0.],
    };
    let d = Demand {
        id: 1,
        design: Forces::default(),
        design_long: Forces::default(),
        normative: load,
        normative_long: load,
    };
    let report = s.check_rows(&[d], &rows).unwrap();
    assert!(
        !report.passed(),
        "Малый эксцентриситет при M={moment} не должен скрывать превышение"
    );
    report.cracks.unwrap().crack_long
}

#[test]
fn continuous_and_mirrored_near_axial_tension() {
    let center = width(0., false);
    assert!((center - 0.2812824).abs() < 1e-6);
    for m in [-0.01, -0.0001, -1e-7, 0., 1e-7, 0.0001, 0.01] {
        let w = width(m, false);
        assert!(w > 0.2 && (w - center).abs() < 0.00005);
        assert!((w - width(-m, true)).abs() < 1e-8);
    }
}
