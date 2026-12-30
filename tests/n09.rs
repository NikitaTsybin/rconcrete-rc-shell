use rconcrete_rc_shell::{
    layered::{
        oriented::{Face, GroupPlan, Layer, OrientedSection},
        Stage,
    },
    Demand, Forces, Settings, Shell,
};

fn plate() -> Shell {
    Shell::plate(
        200.,
        Settings {
            concrete: 2,
            steel: 0,
            ..Default::default()
        },
    )
}
fn grid(a: f64) -> Vec<Layer> {
    (0..4)
        .map(|k| Layer {
            id: k + 1,
            face: if k % 2 == 0 {
                Face::MinusZ
            } else {
                Face::PlusZ
            },
            angle_deg: if k < 2 { a } else { a + 90. },
            group: Some(if k < 2 { 1 } else { 2 }),
            cover_mm: 35.,
            diameter_mm: 20.,
            area_cm2: if k < 2 { 50. } else { 5. },
            max_area_cm2: None,
        })
        .collect()
}
fn demand(design: Forces) -> Demand {
    Demand {
        id: 1,
        design,
        design_long: Forces::default(),
        normative: Forces::default(),
        normative_long: Forces::default(),
    }
}
#[test]
fn tension_is_carried_by_bars_in_both_frames() {
    let shell = plate();
    for a in [0_f64, 45., 17., 135.] {
        let rows = grid(a);
        let (s, c) = (2. * a).to_radians().sin_cos();
        let f = Forces {
            n: [2200. + 1800. * c, 2200. - 1800. * c, 1800. * s],
            m: [0.; 3],
        };
        let sec = OrientedSection::new(&shell, &rows).unwrap();
        let check = sec.resultants([2., 2., 0., 0., 0., 0.], Stage::Design);
        for j in 0..3 {
            assert!((check.n[j] - f.n[j]).abs() < 1e-8);
            assert!(check.m[j].abs() < 1e-8);
        }
        assert!(sec.strength(f, false).unwrap().passed());
        let plan = GroupPlan::new(&shell, &rows).unwrap();
        let d = [demand(f)];
        plan.check_strength(&d, &[50., 5.]).unwrap();
        assert_eq!(plan.design_strength(&d).unwrap().total_cm2, 110.);
    }
}
#[test]
fn concrete_bound_rotates_with_grid_for_both_durations() {
    for a in [0_f64, 17., 17.1, 45., 135.] {
        let (s, c) = (2. * a).to_radians().sin_cos();
        let mut rows = grid(a);
        rows.reverse();
        let p = GroupPlan::new(&plate(), &rows).unwrap();
        for (n, m, long) in [
            (1451., 0., false),
            (0., -73., false),
            (1100., 35., false),
            (1350., 0., true),
            (0., 66., true),
        ] {
            let f = Forces {
                n: [-s * n, s * n, c * n],
                m: [-s * m, s * m, c * m],
            };
            let mut d = demand(f);
            if long {
                d.design_long = f;
                d.design = Forces::default();
            }
            let err = p.check_strength(&[d], &[50., 5.]).unwrap_err();
            assert!(
                err.contains("Предел бетона при сдвиге"),
                "{a} {n} {m} {err}"
            );
        }
    }
}
#[test]
fn three_families_require_equilibrium() {
    let mut rows = grid(45.);
    rows.extend([
        Layer {
            id: 5,
            group: None,
            angle_deg: 0.,
            area_cm2: 5.,
            ..rows[0]
        },
        Layer {
            id: 6,
            group: None,
            angle_deg: 0.,
            area_cm2: 5.,
            ..rows[1]
        },
    ]);
    let p = GroupPlan::new(&plate(), &rows).unwrap();
    let f = Forces {
        n: [2600., 2200., 1800.],
        m: [0.; 3],
    };
    let d = [demand(f)];
    p.check_strength(&d, &[50., 5.]).unwrap();
    assert_eq!(p.design_strength(&d).unwrap().total_cm2, 120.);
    let bad = Forces {
        n: [26000., 22000., 18000.],
        m: [0.; 3],
    };
    assert!(p.check_strength(&[demand(bad)], &[50., 5.]).is_err());
}

#[test]
fn twisting_moment_is_carried_by_diagonal_bars() {
    let shell = plate();
    let mut rows = grid(45.);
    for r in &mut rows {
        r.area_cm2 = 50.;
    }
    let p = GroupPlan::new(&shell, &rows).unwrap();
    // На гранях главные деформации от 0 до 2 ‰, на уровне
    // рядов 1 ± 0,65 ‰. Перемена знака кривизны меняет знак Mxy.
    let sec = OrientedSection::new(&shell, &rows).unwrap();
    for sign in [-1., 1.] {
        let f = sec.resultants([1., 1., 0., 0., 0., 2. * sign], Stage::Design);
        assert!(f.n[2].abs() < 1e-8);
        assert!((f.m[2] + sign * 84.5).abs() < 1e-8);
        assert!(shell.check_concrete_shear(&[demand(f)]).unwrap().is_some());
        p.check_strength(&[demand(f)], &[50., 50.]).unwrap();
        assert_eq!(p.design_strength(&[demand(f)]).unwrap().total_cm2, 200.);
    }
}
