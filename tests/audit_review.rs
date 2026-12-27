use rconcrete_rc_shell::*;
fn covers(x: f64, y: f64) -> Settings {
    Settings {
        asbx: x,
        astx: x,
        asby: y,
        asty: y,
        ..Settings::default()
    }
}
fn demand(f: Forces, r: [f64; 3]) -> Demand {
    let scale = |k: f64| Forces {
        n: f.n.map(|x| x * k),
        m: f.m.map(|x| x * k),
    };
    Demand {
        id: 1,
        design: f,
        design_long: scale(r[0]),
        normative: scale(r[1]),
        normative_long: scale(r[2]),
    }
}
fn service(f: Forces) -> Demand {
    Demand {
        id: 1,
        design: Forces::default(),
        design_long: Forces::default(),
        normative: f,
        normative_long: f,
    }
}
#[test]
fn diameter_endpoint() {
    let q = Shell::plate(
        1000.,
        Settings {
            concrete: 3,
            diameter_mm: 40.,
            ..covers(60., 100.)
        },
    );
    let d = [demand(
        Forces {
            n: [0.; 3],
            m: [600., 450., 80.],
        },
        [0.8, 0.85, 0.7],
    )];
    assert!(q.check(&d, [31.42, 15.71, 25.13, 15.71]).unwrap().passed());
    assert!(q.design(&d).is_ok());
    let rows: RowLayout = std::array::from_fn(|i| {
        [6., 6.03]
            .into_iter()
            .enumerate()
            .map(|(j, area_cm2)| BarRow {
                cover_mm: 40. + 80. * j as f64 + 40. * (i / 2) as f64,
                area_cm2,
                diameter_mm: Some(40.),
            })
            .collect()
    });
    let s = layered::Section::new(&Shell::plate(400., Settings::default()), &rows).unwrap();
    let f = Forces {
        n: [0.; 3],
        m: [85., 0., 0.],
    };
    assert!(s.check(service(f)).unwrap().passed());
}
#[test]
fn factors_and_wall() {
    let mut s: Settings = serde_json::from_str("{}").unwrap();
    assert_eq!(STEEL[1].3, 390.);
    assert_eq!(s.concrete_factors.multipliers(true), [0.9; 2]);
    let d = [demand(
        Forces {
            n: [0., -2300., 0.],
            m: [0., 10., 0.],
        },
        [0.8, 0.87, 0.7],
    )];
    let pass = |s| {
        Shell::wall(200., s, 3., 2.1)
            .check(&d, [2., 2., 3., 3.])
            .unwrap()
            .passed()
    };
    assert!(pass(covers(35., 35.)));
    s = covers(35., 35.);
    s.concrete_factors.gamma_b3 = 0.85;
    assert_eq!(s.concrete_factors.multipliers(true), [0.9 * 0.85, 0.9]);
    assert!(!pass(s));
    s.concrete_factors.gamma_b3 = f64::NAN;
    assert!(s.validate_source().is_err());
}
#[test]
fn noise() {
    let s = Shell::wall(200., covers(35., 35.), 3.6, 3.6);
    let d = |my| {
        [demand(
            Forces {
                n: [0., -2400., 0.],
                m: [0., my, 0.],
            },
            [0.8, 1. / 1.2, 0.8 / 1.2],
        )]
    };
    let a = s.design(&d(0.)).unwrap().areas;
    for my in [-0.001, 1e-8, 1.] {
        assert_eq!(s.design(&d(my)).unwrap().areas, a);
    }
    assert!(s.strip(d(25.)[0], a, 0.).unwrap().design_reverse.is_none());
}
#[test]
fn axial_force_at_onset() {
    let mut s = Shell::plate(
        400.,
        Settings {
            diameter_mm: 16.,
            ..covers(40., 50.)
        },
    );
    let f = Forces {
        n: [-1000., 0., 0.],
        m: [200., 0., 0.],
    };
    let rows: RowLayout = std::array::from_fn(|i| {
        vec![BarRow {
            cover_mm: if i < 2 { 40. } else { 50. },
            area_cm2: 4.,
            diameter_mm: Some(16.),
        }]
    });
    for (path, w) in [(CrackPath::Proportional, 0.298), (CrackPath::FixedN, 0.397)] {
        s.settings.crack_path = path;
        let v = s.check(&[service(f)], [4.; 4]).unwrap();
        let a = v.cracks.unwrap().crack_long;
        assert!((a - w).abs() < 0.001, "{a}");
        let r = layered::Section::new(&s, &rows)
            .unwrap()
            .service(f, f)
            .unwrap();
        assert!(r.long_mm > 0. && r.crack_full.unwrap().path == path);
    }
}
#[test]
fn hidden_peak() {
    let s = Shell::plate(
        200.,
        Settings {
            diameter_mm: 20.,
            ..covers(40., 40.)
        },
    );
    for deg in [0_f64, 0.5, -11.5] {
        let (sn, c) = deg.to_radians().sin_cos();
        let rotate = |[x, y, z]: [f64; 3]| {
            [
                x * c * c + y * sn * sn + 2. * z * c * sn,
                x * sn * sn + y * c * c - 2. * z * c * sn,
                (y - x) * sn * c + z * (c * c - sn * sn),
            ]
        };
        let f = Forces {
            n: rotate([170.0988, 0., 0.]),
            m: rotate([8.50494, 0., -3.77997]),
        };
        let v = s.check(&[service(f)], [3.5; 4]).unwrap().cracks.unwrap();
        assert!((v.crack_long - 0.124152).abs() < 0.00001, "{v:?}");
    }
}

fn layout(x: f64, y: f64, a: f64) -> RowLayout {
    std::array::from_fn(|i| {
        vec![BarRow {
            cover_mm: if i < 2 { x } else { y },
            area_cm2: a,
            diameter_mm: None,
        }]
    })
}
#[test]
fn torsion_budget() {
    let shell = Shell::plate(200., covers(35., 35.));
    for m in [69., 70., 71., 72., 79., 80., 81., 82.] {
        let d = [demand(
            Forces {
                n: [0.; 3],
                m: [0., 0., m],
            },
            [0.9, 0.8, 0.7],
        )];
        // Исходная серия 79–82 выше физического предела B25. Проверяем
        // отказ и сохраняем контроль расхода при тех же усилиях для B30.
        let mut shell = shell;
        if m > 72.5 {
            assert!(shell.design(&d).unwrap_err().contains("Mxy"));
            assert_eq!(
                shell
                    .check(&d, [20.; 4])
                    .unwrap()
                    .concrete_shear_failure()
                    .unwrap()
                    .m_limit,
                72.5
            );
            shell.settings.concrete = 3;
        }
        let c = shell.design(&d).unwrap();
        println!("Mxy={m}, {:?}", c.areas);
        assert!(c.areas.iter().sum::<f64>() <= 52.8 + 1e-8);
        assert!(shell.check(&d, c.areas).unwrap().passed());
    }
}
#[test]
fn constrained_layered() {
    let d = demand(
        Forces {
            n: [0.; 3],
            m: [-32., -19., 19.],
        },
        [0.7, 0.85, 0.6],
    );
    for max in [0.35, 0.36, 0.37] {
        let s = Shell::plate(
            200.,
            Settings {
                concrete: 3,
                maximum_percent: Some(max),
                ..covers(43., 31.)
            },
        );
        let r = layered::design(s, &[d], &layout(43., 31., f64::INFINITY), [None; 4]).unwrap();
        println!("Max={max}, {:?}", r.rows.each_ref().map(|g| g[0].area_cm2));
        assert!(layered::Section::new(&s, &r.rows)
            .unwrap()
            .check(d)
            .unwrap()
            .passed());
    }
}
#[test]
fn second_order_still_checks_minimum() {
    let mut s = Shell::wall(200., covers(45., 35.), 3., 2.4);
    s.second_order = true;
    let d = demand(
        Forces {
            n: [0., -2700., 0.],
            m: [0.; 3],
        },
        [1., 0., 0.],
    );
    let r = layered::design(s, &[d], &layout(45., 35., 100.), [None; 4]).unwrap();
    println!(
        "Second order {:?}",
        r.rows.each_ref().map(|g| g[0].area_cm2)
    );
    assert!(r.rows[2][0].area_cm2 > 2. && r.rows[3][0].area_cm2 > 2.);
}
#[test]
fn diagnostic_limits() {
    let s = Shell::plate(200., covers(35., 45.));
    let d = [demand(
        Forces {
            n: [0., 0., 1300.],
            m: [0., 0., 120.],
        },
        [0., 0., 0.],
    )];
    assert!(s.check(&d, [1131.; 4]).is_err());
    let v = s.review_rows(&d, &layout(35., 45., 12.)).unwrap();
    assert!(matches!(v[0],Review::Shear{limit,..} if (limit-870.).abs()<1e-9));
    assert!(matches!(v[1],Review::Torsion{limit,..} if (limit-58.).abs()<1e-9));
    let s = Shell::wall(160., covers(45., 35.), 4., 4.);
    let d = demand(
        Forces {
            n: [0., -100., 0.],
            m: [0., 10.4, 0.],
        },
        [0.8, 0.85, 0.7],
    );
    assert!(
        matches!(s.review_rows(&[d],&layout(45.,35.,1.6)).unwrap()[0], Review::WallMinimum{reference,..} if (reference-3.125).abs()<1e-8)
    );
    let s = Shell::plate(
        200.,
        Settings {
            concrete: 5,
            ..covers(35., 45.)
        },
    );
    let d = demand(
        Forces {
            n: [0.; 3],
            m: [16.43, 0., 0.],
        },
        [1., 0.87, 0.87],
    );
    let v = s.review_rows(&[d], &layout(35., 45., 2.)).unwrap();
    println!("{v:?}");
    assert!(matches!(v[0], Review::CrackingMoment { group: 0, .. }));
}

#[test]
fn fixed_n_layered_gradient_and_pure_bending() {
    let mut p = Shell::plate(
        400.,
        Settings {
            diameter_mm: 16.,
            ..covers(40., 50.)
        },
    );
    let f = Forces {
        n: [-1000., 0., 0.],
        m: [200., 0., 0.],
    };
    let pure = Forces { n: [0.; 3], ..f };
    let reference = p.check(&[service(pure)], [16.; 4]).unwrap().cracks.unwrap();
    p.settings.crack_path = CrackPath::FixedN;
    let v = p.check(&[service(pure)], [16.; 4]).unwrap().cracks.unwrap();
    assert!((v.crack_long - reference.crack_long).abs() < 1e-8);
    let sec = |delta: f64| {
        let mut r = layout(40., 50., 16.);
        r[0][0].area_cm2 += delta;
        layered::Section::new(&p, &r).unwrap()
    };
    let (response, g) = sec(0.).service_gradient(f, f).unwrap();
    assert!(response.long_mm > 0.);
    let a = sec(-0.001).service(f, f).unwrap();
    let b = sec(0.001).service(f, f).unwrap();
    for (i, d) in g.iter().enumerate() {
        let diff = (b.rows[i].long_mm - a.rows[i].long_mm) / 0.002;
        assert!((d.long[0] - diff).abs() < 1e-6, "{i} {diff} {:?}", d.long);
    }
}

#[test]
fn transition_between_axial_and_bending_cracking() {
    let p = Shell::plate(
        1100.,
        Settings {
            concrete: 5,
            crack_path: CrackPath::FixedN,
            ..Default::default()
        },
    );
    let rows = [
        vec![
            BarRow {
                cover_mm: 56.0,
                area_cm2: 76.90618815987814,
                diameter_mm: Some(32.0),
            },
            BarRow {
                cover_mm: 122.0,
                area_cm2: 0.1338118401218651,
                diameter_mm: Some(32.0),
            },
        ],
        vec![BarRow {
            cover_mm: 72.0,
            area_cm2: 20.22,
            diameter_mm: Some(28.0),
        }],
        vec![
            BarRow {
                cover_mm: 88.0,
                area_cm2: 76.90618815987814,
                diameter_mm: Some(32.0),
            },
            BarRow {
                cover_mm: 158.0,
                area_cm2: 60.263811840121846,
                diameter_mm: Some(32.0),
            },
        ],
        vec![BarRow {
            cover_mm: 44.0,
            area_cm2: 20.22,
            diameter_mm: Some(28.0),
        }],
    ];
    let tensor = |n: [f64; 3], m: [f64; 3]| Forces {
        n: n.map(|v| v * 9.80665 * 1.1),
        m: m.map(|v| v * 9.80665),
    };
    let mut d = service(tensor([95.966, 182.78, 90.725], [42.342, 129.32, 29.331]));
    d.normative_long = tensor([88.163, 166.69, 81.836], [39.65, 118.2, 26.22]);
    let v = p.check_rows(&[d], &rows).unwrap();
    assert!(v.cracks.unwrap_err().contains("равновесия при образовании"));
}
