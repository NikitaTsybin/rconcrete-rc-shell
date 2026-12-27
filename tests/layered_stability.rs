use rconcrete_rc_shell::layered::*;
use rconcrete_rc_shell::ConcreteFactors;

fn row(cover_mm: f64, diameter_mm: f64) -> BarRow {
    BarRow {
        area_cm2: f64::INFINITY,
        cover_mm,
        diameter_mm: Some(diameter_mm),
    }
}
fn forces(v: [f64; 6], delta: f64) -> Load {
    let a = |i: usize| v[i] * 9.80665;
    Load {
        n: [a(0) * 0.3, a(1) * 0.3, a(2) * 0.3],
        m: [a(3), a(4) + delta, a(5)],
    }
}
fn wall_demands(delta: f64) -> [Demand; 3] {
    // Три конкурирующих РСУ. Меняем только My при отрицательном Ny.
    [
        (
            1,
            [-54.153, -261.89, 436.9, -0.7043, -3.0419, 0.72333],
            [-49.629, -230.79, 389.67, -0.63792, -2.7873, 0.64135],
        ),
        (
            2,
            [-28.848, -272.19, 460.07, 0.30339, 1.3899, 0.80295],
            [-25.584, -240.34, 410.99, 0.3059, 1.3728, 0.72954],
        ),
        (
            3,
            [-26.665, -239.55, 428.29, 0.48425, 2.0443, 0.69902],
            [-24.224, -222.84, 395.68, 0.43513, 1.8438, 0.64099],
        ),
    ]
    .map(|(id, f, g)| Demand {
        id,
        design: forces(f, delta),
        design_long: forces(g, delta),
        normative: Load::default(),
        normative_long: Load::default(),
    })
}

#[test]
fn competing_wall_cases_remain_stable() {
    let shell = Shell::wall(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            wall_height: true,
            wall_height_mm: Some(4250.),
            wall_length_factor: 0.8,
            minimum_percent: 0.1,
            concrete_factors: ConcreteFactors {
                gamma_b3: 0.85,
                ..Default::default()
            },
            asbx: 48.,
            astx: 48.,
            asby: 70.,
            asty: 70.,
            diameter_mm: 28.,
            ..Default::default()
        },
        4.25,
        3.4,
    );
    let lim = std::array::from_fn(|j| {
        if j < 2 {
            vec![
                BarRow {
                    area_cm2: std::f64::consts::PI * 6.4,
                    ..row(48., 16.)
                },
                row(98., 28.),
            ]
        } else {
            vec![row(70., 28.)]
        }
    });
    let solve = |delta| {
        let demands = wall_demands(delta);
        let r = design(shell, &demands, &lim, [None; 4]).unwrap();
        assert!(shell
            .check_layered_strength_rows(&demands, &r.rows)
            .unwrap()
            .is_none());
        r.rows.map(|g| g.iter().map(|b| b.area_cm2).sum::<f64>())
    };
    let a = solve(0.);
    for delta in [-1e-10, 1e-10, -0.001, 0.001] {
        let b = solve(delta);
        assert!(
            a.iter().zip(b).all(|(x, y)| (x - y).abs() < 0.001),
            "{delta} {a:?} {b:?}"
        );
    }
}

#[test]
fn plate_axis_and_load_permutations_preserve_rows() {
    let shell = Shell::plate(
        400.,
        Settings {
            concrete: 5,
            ..Default::default()
        },
    );
    let mut lim = [35., 44., 60., 54.].map(|z| vec![row(z, 20.)]);
    let mut d = wall_demands(0.);
    for c in &mut d {
        c.design.m[0] += 100.;
        c.normative = Load {
            n: [100., 20., 5.],
            m: [75., 40., 55.],
        };
        c.normative_long = c.normative;
    }
    let a = design(shell, &d, &lim, [None; 4]).unwrap();
    d.reverse();
    let b = design(shell, &d, &lim, [None; 4]).unwrap();
    assert_eq!(a.rows, b.rows);
    assert_eq!(a.strength, b.strength);
    assert_eq!(a.critical, b.critical);
    lim.rotate_left(2);
    for c in &mut d {
        for f in [
            &mut c.design,
            &mut c.design_long,
            &mut c.normative,
            &mut c.normative_long,
        ] {
            f.m.swap(0, 1);
            f.n.swap(0, 1);
        }
    }
    let mut c = design(shell, &d, &lim, [None; 4]).unwrap();
    c.rows.rotate_left(2);
    c.strength.rotate_left(2);
    assert_eq!(a.rows, c.rows);
    assert_eq!(a.strength, c.strength);
    assert_eq!(a.short_mm, c.short_mm);
    assert_eq!(a.long_mm, c.long_mm);
}
