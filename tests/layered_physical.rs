use rconcrete_rc_shell::layered::*;
fn model(split: bool) -> Section {
    let shell = Shell::plate(
        200.,
        Settings {
            concrete: 0,
            ..Settings::default()
        },
    );
    let rows = std::array::from_fn(|_| {
        if split {
            vec![bar(24., 5.), bar(45., 6.)]
        } else {
            vec![bar((24. * 5. + 45. * 6.) / 11., 11.)]
        }
    });
    Section::new(&shell, &rows).unwrap()
}
fn bar(cover_mm: f64, area_cm2: f64) -> BarRow {
    BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: Some(16.),
    }
}
fn check(a: f64, b: f64, e: f64) {
    assert!((a - b).abs() < e, "{a} {b}")
}
fn force(n: f64) -> Load {
    Load {
        n: [n, 0., 0.],
        m: [0.; 3],
    }
}
#[test]
fn displaced_tensor_and_levels() {
    // Scalar removes only the X bars from the X stress. Neither orthogonal
    // family displaces the concrete contribution to in-plane shear.
    let s = model(true);
    let r = s.resultants([-0.1, -0.1, 0.02, 0., 0., 0.], Stage::Design);
    check(r.n[0], -2.4 * (200. - 2.2) - 20. * 2.2, 1e-8);
    check(r.n[2], 0.24 * 200., 1e-8);
    check(r.m[0], 0., 1e-10);
    let q = [-0.1, -0.1, 0., 0.05, 0., 0.];
    let g = s.resultants(q, Stage::Design);
    let avg = model(false).resultants(q, Stage::Design);
    let z2 = 2. * (0.5 * 76. * 76. + 0.6 * 55. * 55.);
    check(
        g.m[0],
        -(24. * 200_f64.powi(3) / 12. + (200. - 24.) * z2) * 0.05 / 100000.,
        1e-7,
    );
    assert!((avg.m[0] - g.m[0]).abs() > 0.01);
    let state = s.strength(g, false).unwrap();
    for (x, y) in q.into_iter().zip(state.q) {
        check(x, y, 1e-7);
    }
}
#[test]
fn axial_crack() {
    let s = model(true);
    let ncr = 1.1 * (200. - 2.2) + 20. * 2.2;
    let v = s.service(force(ncr * 0.999), force(-50.)).unwrap();
    assert!(v.crack_full.is_none() && v.crack_sustained.is_none());
    assert_eq!(v.short_mm, 0.);
    let v = s.service(force(2. * ncr), force(ncr)).unwrap();
    let c = v.crack_full.unwrap();
    check(c.lambda, 0.5, 2e-8);
    check(c.before.q[0], 0.1, 2e-7);
    check(c.after.q[0], ncr / 440., 2e-7);
    check(v.crack_sustained.unwrap().lambda, 1., 2e-8);
    assert_eq!(v.rows.len(), 8);
    check(v.rows[0].full.phi3, 1.2, 1e-8);
    check(v.rows[0].full.sigma_crc, ncr / 2.2, 1e-5);
    check(v.rows[0].full.tension_area, 11., 1e-8);
    check(v.rows[0].full.psi, 0.6, 1e-8);
    check(
        v.rows[0].short_mm,
        v.rows[0].full.width + 0.4 * v.rows[0].sustained.width,
        1e-10,
    );
}
#[test]
fn bending_and_ray() {
    let s = model(true);
    let q = [0., 0., 0., -0.15, 0., 0.];
    let f = s.resultants(q, Stage::Before);
    let v = s
        .service(
            Load {
                n: f.n.map(|x| x * 1.6),
                m: f.m.map(|x| x * 1.6),
            },
            Load::default(),
        )
        .unwrap();
    let c = v.crack_full.unwrap();
    check(c.lambda, 1. / 1.6, 1e-7);
    check(c.before.q[3], -0.15, 1e-6);
    assert!(v.rows[0].full.sigma > v.rows[1].full.sigma);
    assert_eq!(v.rows[2].full.width, 0.);
}
#[test]
fn inclined_ray() {
    let s = model(true);
    let f = Load {
        n: [50., 70., 100.],
        m: [10., 4., 5.],
    };
    let v = s.service(f, Load::default()).unwrap();
    let c = v.crack_full.unwrap();
    for (q, stage, k) in [
        (c.before.q, Stage::Before, c.lambda),
        (c.after.q, Stage::Cracked, c.lambda),
        (v.full.q, Stage::Cracked, 1.),
    ] {
        let a = s.resultants(q, stage);
        for i in 0..3 {
            check(a.n[i], k * f.n[i], 1e-6);
            check(a.m[i], k * f.m[i], 1e-6);
        }
    }
    assert!(c.angle_rad.sin().abs() > 0.01);
}
#[test]
fn failure_not_clear() {
    let s = model(true);
    assert!(s.service(force(1e6), Load::default()).is_err());
}
