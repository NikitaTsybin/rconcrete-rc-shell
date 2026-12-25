use rconcrete_rc_shell::layered::*;
fn section(a: [f64; 4]) -> Section {
    let sh = Shell::plate(
        300.,
        Settings {
            concrete: 5,
            ..Default::default()
        },
    );
    Section::new(
        &sh,
        &std::array::from_fn(|j| {
            vec![
                BarRow {
                    cover_mm: 30. + (j / 2) as f64 * 16.,
                    area_cm2: 10.,
                    diameter_mm: Some(16.),
                },
                BarRow {
                    cover_mm: 70. + (j / 2) as f64 * 14.,
                    area_cm2: a[j],
                    diameter_mm: Some(28.),
                },
            ]
        }),
    )
    .unwrap()
}
#[test]
fn gradients_of_widths() {
    let a = [11., 8., 9., 10.];
    let section0 = section(a);
    let mut count = 0;
    let mut err = 0_f64;
    let mut opened = 0;
    for i in 0..21 {
        let t = i as f64;
        let f = Load {
            n: [110. + 5. * t, 80. + t * 20., 23. + t],
            m: [70. + t, 42. - t, 13. + 0.5 * t],
        };
        let l = Load {
            n: f.n.map(|v| 0.75 * v),
            m: f.m.map(|v| 0.72 * v),
        };
        let (v, g) = section0.service_gradient(f, l).unwrap();
        if v.crack_full.is_some() {
            opened += 1;
        }
        for j in 0..4 {
            let h = 0.0002;
            let at = |x| {
                let mut b = a;
                b[j] += x;
                section(b).service(f, l).unwrap()
            };
            let plus = at(h);
            let minus = at(-h);
            for (k, d) in g.iter().enumerate() {
                let x = &plus.rows[k];
                let y = &minus.rows[k];
                for (u, z) in [
                    (d.long[j], (x.long_mm - y.long_mm) / (2. * h)),
                    (d.short[j], (x.short_mm - y.short_mm) / (2. * h)),
                ] {
                    assert!(u.is_finite() && z.is_finite());
                    err = err.max((u - z).abs());
                    count += 1;
                }
            }
        }
    }
    eprintln!("Проверено {count}, трещина в {opened}, погрешность {err:e}");
    assert!(opened >= 15 && err < 2e-6);
}
