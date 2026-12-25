use rconcrete_rc_shell::layered::*;

#[test]
fn skew_wall_load_recheck() {
    let shell = Shell::wall(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            asbx: 48.,
            astx: 48.,
            asby: 70.,
            asty: 70.,
            minimum_percent: 0.1,
            ..Default::default()
        },
        4.25,
        3.4,
    );
    let design = Load {
        n: [-65., -465., -455.],
        m: [-8., -34., 8.],
    };
    let design_long = Load {
        n: [-56., -425., -420.],
        m: [-6., -27., 7.],
    };
    let d = Demand {
        design_long,
        ..pair(design, Load::default())
    };
    let lim = std::array::from_fn(|i| {
        vec![BarRow {
            cover_mm: if i < 2 { 48. } else { 70. },
            area_cm2: 100.,
            diameter_mm: Some(if i < 2 { 16. } else { 28. }),
        }]
    });
    let result = rconcrete_rc_shell::layered::design(shell, &[d], &lim, [None; 4]).unwrap();
    let areas = std::array::from_fn(|i| result.rows[i][0].area_cm2);
    let corr = shell.strip(d, areas, std::f64::consts::FRAC_PI_2).unwrap();
    let sec = Section::new(
        &Shell {
            second_order: true,
            ..shell
        },
        &result.rows,
    )
    .unwrap();
    for (mut load, my, long) in [
        (design, corr.design[1], false),
        (design_long, corr.design_long[1], true),
    ] {
        load.m[1] = my;
        let r = sec.strength(load, long).unwrap();
        assert!(r.passed() && r.residual < 1e-6);
    }
}
fn f(x: f64, y: f64, g: f64, m: f64) -> Load {
    Load {
        n: [x, y, g],
        m: [m, -0.3 * m, 0.2 * m],
    }
}
fn pair(full: Load, sl: Load) -> Demand {
    Demand {
        id: 25,
        design: full,
        design_long: Load::default(),
        normative: sl,
        normative_long: sl,
    }
}
fn limits() -> RowLayout {
    std::array::from_fn(|_| {
        vec![
            BarRow {
                cover_mm: 30.,
                area_cm2: 5.,
                diameter_mm: Some(16.),
            },
            BarRow {
                cover_mm: 70.,
                area_cm2: 100.,
                diameter_mm: Some(28.),
            },
        ]
    })
}
fn shell() -> Shell {
    Shell::plate(
        300.,
        Settings {
            concrete: 5,
            minimum_percent: 0.1,
            maximum_percent: Some(10.),
            ..Default::default()
        },
    )
}
#[test]
fn active_rows_and_verified_result() {
    let d = [
        pair(f(1000., 0., 0., 0.), f(830., 0., 0., 0.)),
        Demand {
            id: 26,
            ..pair(f(0., 260., 60., 20.), f(0., 220., 50., 17.))
        },
    ];
    let s = shell();
    let r = design(s, &d, &limits(), [None; 4]).unwrap();
    let final_sec = Section::new(&s, &r.rows).unwrap();
    let base = Section::new(&s, &r.strength).unwrap();
    for x in d {
        assert!(base.strength(x.design, false).unwrap().passed());
        assert!(final_sec.check(x).unwrap().passed());
    }
    assert!(r.rows[0].len() == 2 && r.rows[0][0].area_cm2 == 5.);
    for (u, v) in r.rows.iter().zip(r.strength) {
        for (i, b) in v.iter().enumerate() {
            assert!(u[i].area_cm2 >= b.area_cm2 - 1e-10);
        }
    }
}

#[test]
fn input_is_checked_before_search() {
    let d = pair(f(100., 0., 0., 0.), Load::default());
    assert!(design(shell(), &[d, d], &limits(), [None; 4]).is_err());
    let mut reversed = limits();
    reversed[1].reverse();
    assert!(design(shell(), &[d], &reversed, [None; 4]).is_err());
    for area_cm2 in [f64::NAN, -1., 6.] {
        let bg = rconcrete_rc_shell::Background {
            diameter_mm: 16.,
            area_cm2,
        };
        assert!(design(shell(), &[d], &limits(), [Some(bg); 4]).is_err());
    }
}
#[test]
fn no_false_success_beyond_upper_bound() {
    let s = shell();
    let mut l = limits();
    for b in &mut l {
        b.truncate(1);
    }
    assert!(design(
        s,
        &[pair(f(1100., 0., 0., 0.), Load::default())],
        &l,
        [None; 4]
    )
    .is_err());
}
#[test]
fn wall_with_both_eccentricities() {
    let mut s = shell();
    s.settings.asby = 30.;
    s.settings.asty = 30.;
    s = Shell::wall(300., s.settings, 4.25, 3.4);
    let mut lim = limits();
    for l in &mut lim[2..] {
        l.truncate(1);
        l[0].area_cm2 = 100.;
    }
    let d = pair(f(0., -1800., 20., 0.), Load::default());
    let r = design(s, &[d], &lim, [None; 4]).unwrap();
    let a = std::array::from_fn(|i| r.rows[i].iter().map(|b| b.area_cm2).sum());
    let w = s.strip(d, a, std::f64::consts::FRAC_PI_2).unwrap();
    assert!(w.design[1] > 18.);
    s.second_order = true;
    let sec = Section::new(&s, &r.rows).unwrap();
    for v in [w.design, w.design_reverse.unwrap()] {
        let mut f = d.design;
        f.m[1] = v[1];
        assert!(sec.strength(f, false).unwrap().passed());
    }
}
