use rconcrete_rc_shell::layered::*;
fn bar(area_cm2: f64, cover_mm: f64) -> BarRow {
    BarRow {
        area_cm2,
        cover_mm,
        diameter_mm: Some(20.),
    }
}
fn demand(f: Load, s: Load) -> Demand {
    Demand {
        id: 35,
        design: f,
        design_long: Load::default(),
        normative: s,
        normative_long: s,
    }
}
#[test]
fn gradients_preserve_strength_and_verify_service() {
    let sh = Shell::plate(
        300.,
        Settings {
            concrete: 5,
            minimum_percent: 0.5,
            maximum_percent: Some(10.),
            acrcl: 0.07,
            acrcsh: 0.10,
            ..Default::default()
        },
    );
    let lim = std::array::from_fn(|j| {
        vec![
            bar(10., 30. + (j / 2) as f64 * 12.),
            bar(100., 70. + (j / 2) as f64 * 14.),
        ]
    });
    let f = Load {
        n: [110., 80., 23.],
        m: [70., 42., 13.],
    };
    let mut d = demand(
        Load {
            n: f.n.map(|x| x * 1.1),
            m: f.m.map(|x| x * 1.1),
        },
        f,
    );
    d.normative_long = Load {
        n: f.n.map(|x| x * 0.75),
        m: f.m.map(|x| x * 0.72),
    };
    let mut d2 = d;
    d2.id += 1;
    d2.normative.m[0] *= -1.;
    d2.normative_long.m[0] *= -1.;
    let ds = [d, d2];

    {
        let r = design(sh, &ds, &lim, [None; 4]).unwrap();
        for (u, b) in r.rows.iter().zip(&r.strength) {
            assert!(u.len() >= b.len());
            assert!(u
                .iter()
                .zip(b)
                .all(|(p, q)| p.cover_mm == q.cover_mm && p.area_cm2 >= q.area_cm2 - 1e-9));
        }
        let s = Section::new(&sh, &r.rows).unwrap();
        assert!(ds.iter().all(|d| s.check(*d).is_ok_and(|v| v.passed())));
        assert!(r.long_mm <= sh.settings.acrcl && r.short_mm <= sh.settings.acrcsh);
        assert!(
            r.rows.iter().flatten().map(|b| b.area_cm2).sum::<f64>()
                > r.strength.iter().flatten().map(|b| b.area_cm2).sum::<f64>()
        );
    }
}
#[test]
fn gradients_cannot_ignore_capacity() {
    let sh = Shell::plate(
        300.,
        Settings {
            concrete: 5,
            minimum_percent: 0.1,
            ..Default::default()
        },
    );
    let lim = std::array::from_fn(|_| vec![bar(3., 30.)]);
    let ds = [demand(
        Load::default(),
        Load {
            n: [1500., 100., 15.],
            m: [65., 10., 0.],
        },
    )];
    {
        assert!(design(sh, &ds, &lim, [None; 4]).is_err());
    }
}
