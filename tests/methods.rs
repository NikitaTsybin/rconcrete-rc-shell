use rconcrete_rc_shell::*;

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
