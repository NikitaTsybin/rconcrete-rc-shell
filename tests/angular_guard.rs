use rconcrete_rc_shell::{Demand, DesignMethod, Forces, Settings, Shell};

// Случай 4230. На обоих сочетаниях моменты равны нулю, но знаки
// продольных усилий отличаются. В прежней версии поиск исчерпывал пределы.
#[test]
fn near_axial_equilibrium_4230() {
    let slab = Shell::plate(
        400.,
        Settings {
            concrete: 9,
            asbx: 35.,
            astx: 35.,
            asby: 54.,
            asty: 48.,
            diameter_mm: 25.,
            ..Default::default()
        },
    );
    let membrane = |n| Forces { n, m: [0.; 3] };
    let d = [
        Demand {
            id: 1,
            design: membrane([322.1379166393253, 200.30187535251207, 186.63591552704443]),
            design_long: membrane([261.25225310478487, 162.44382773340817, 151.36080207629416]),
            normative: membrane([210.722373823272, 131.0248948520762, 122.08548304660334]),
            normative_long: membrane([203.7767574217322, 126.70618563205838, 118.06142561950945]),
        },
        Demand {
            id: 2,
            design: membrane([-5.036331406849941, -314.98477785741085, -55.793885983422236]),
            design_long: membrane([
                -2.6063401154092993,
                -163.00703745517384,
                -28.873763754978956,
            ]),
            normative: membrane([
                -3.7832374303807206,
                -236.61314264774694,
                -41.911760920217475,
            ]),
            normative_long: membrane([-2.0329452900192537, -127.1454892150356, -22.52153572888359]),
        },
    ];
    // Независимое свидетельство существования подходящей раскладки.
    assert!(slab.check(&d, [5.87, 5.85, 4.34, 5.84]).unwrap().passed());
    for method in [DesignMethod::Angular, DesignMethod::Combined] {
        let r = slab.design_with_method(&d, method).unwrap();
        assert!(slab.check(&d, r.areas).unwrap().passed());
        assert_eq!(r.strength_areas, Some(r.areas));
        assert!(r.areas.iter().sum::<f64>() < 22.);
    }
}

// Случай 690. Прежде добор по раскрытию приводил к отказу по прочности
// при 119,9°. Восстановление не должно уменьшать ни одну площадь.
#[test]
fn angular_recovers_after_crack_top_up() {
    let s = Shell::plate(
        500.,
        Settings {
            concrete: 1,
            minimum_percent: 0.12,
            diameter_mm: 16.,
            acrcl: 0.2,
            asbx: 33.,
            astx: 29.,
            asby: 49.,
            asty: 55.,
            ..Default::default()
        },
    );
    let d = [
        load_case(
            1,
            [17.03388590863333, -108.90448960068741, 228.43797618017985],
            [-497.98963754952445, -26.76781431769304, 253.3134826202012],
            0.7556491459402654,
            0.6739063224965156,
        ),
        load_case(
            2,
            [-264.0748809685844, 88.11177513449888, -40.166241336054135],
            [301.73268925504175, 285.09418077537515, 230.15456249488332],
            0.8124201661293634,
            0.754778734034337,
        ),
    ];
    let c = s.design_with_method(&d, DesignMethod::Angular).unwrap();
    let base = c.strength_areas.unwrap();
    let uls = d.map(|v| Demand {
        normative: Forces::default(),
        normative_long: Forces::default(),
        ..v
    });
    assert!(s.check(&uls, base).unwrap().passed());
    assert!(c.areas.iter().zip(base).all(|(&a, b)| a >= b));
    assert_ne!(base, c.areas);
    let checked = s.check(&d, c.areas).unwrap();
    assert!(checked.passed());
    let cracks = checked.cracks.unwrap();
    assert!((c.crack_short - cracks.crack_short).abs() < 1e-8);
    assert!((c.crack_long - cracks.crack_long).abs() < 1e-8);
}

fn load_case(id: u64, n: [f64; 3], m: [f64; 3], q: f64, l: f64) -> Demand {
    let design = Forces { n, m };
    let scale = |f: Forces, k: f64| Forces {
        n: f.n.map(|x| x * k),
        m: f.m.map(|x| x * k),
    };
    let mut design_long = scale(design, l);
    design_long.m[2] *= -0.65;
    design_long.n[2] *= 0.4;
    Demand {
        id,
        design,
        design_long,
        normative: scale(design, q),
        normative_long: scale(design_long, 0.78),
    }
}

// Прежний адаптивный подбор принимал обе раскладки. Повторяем угловую
// проверку исходных площадей и убеждаемся, что исправленный подбор проходит.
#[test]
fn angular_finds_missed_integer_and_fractional_directions() {
    for (s, d, old, angle) in [
        (
            Shell::plate(
                400.,
                Settings {
                    concrete: 1,
                    asbx: 31.,
                    astx: 30.,
                    asby: 47.,
                    asty: 49.,
                    diameter_mm: 25.,
                    acrcl: 0.2,
                    ..Default::default()
                },
            ),
            load_case(
                1272,
                [95.58693232161941, 194.66655910865825, -216.05977340170938],
                [107.69710602837091, -159.41598110218118, 106.23258389155448],
                0.899771581717026,
                0.7859943816533241,
            ),
            [13.11, 6.19, 6.19, 21.12],
            127.,
        ),
        (
            Shell::plate(
                300.,
                Settings {
                    concrete: 0,
                    steel: 1,
                    minimum_percent: 0.08,
                    asbx: 32.,
                    astx: 37.,
                    asby: 58.,
                    asty: 52.,
                    diameter_mm: 16.,
                    ..Default::default()
                },
            ),
            load_case(
                1278,
                [119.8314571937128, 17.4378043018089, -101.47247495328568],
                [215.53376626464416, 150.35113412273998, 121.09067207106922],
                0.7569812427435029,
                0.40740283801666277,
            ),
            [94.8, 8.39, 27.55, 8.37],
            71.5,
        ),
    ] {
        let f = s.check(&[d], old).unwrap().strength_failure.unwrap();
        assert_eq!(f.combination, d.id);
        assert!((f.angle_rad.to_degrees() - angle).abs() < 1e-6);
        // Для 1278 проверка направления выше по-прежнему на исходном B15.
        // Подбор при |Mxy| > 95,625 невозможен. Повторяем его для B25.
        let mut s = s;
        if d.id == 1278 {
            assert!(s
                .design_with_method(&[d], DesignMethod::Angular)
                .unwrap_err()
                .contains("Nxy"));
            let failure = s
                .check(&[d], old)
                .unwrap()
                .concrete_shear_failure()
                .unwrap();
            assert_eq!(failure.m_limit, 95.625);
            s.settings.concrete = 2;
        }
        let c = s.design_with_method(&[d], DesignMethod::Angular).unwrap();
        assert!(s.check(&[d], c.areas).unwrap().passed());
        assert!(s
            .check(&[d], c.strength_areas.unwrap())
            .unwrap()
            .strength_failure
            .is_none());
    }
}

#[test]
fn near_axial_equilibrium_3690() {
    let slab = Shell::plate(
        500.,
        Settings {
            concrete: 4,
            steel: 1,
            asbx: 35.,
            astx: 37.,
            asby: 57.,
            asty: 54.,
            diameter_mm: 28.,
            ..Default::default()
        },
    );
    let membrane = |n| Forces { n, m: [0.; 3] };
    let d = [
        Demand {
            id: 1,
            design: membrane([143.82627906564238, 336.36798213052964, -245.9313556558577]),
            design_long: membrane([124.76991715078539, 291.8006746420003, -213.34651128641886]),
            normative: membrane([127.47491006926325, 298.1268691008759, -217.97183135867866]),
            normative_long: membrane([97.3205353776126, 227.60452622076022, -166.41027880340673]),
        },
        Demand {
            id: 2,
            design: membrane([-62.23656849001741, 130.84115949682808, -98.3597290453604]),
            design_long: membrane([-39.44434140851488, 82.92461314454762, -62.33850656365337]),
            normative: membrane([-58.72691461233132, 123.4627452633595, -92.81301249546621]),
            normative_long: membrane([-30.766586298641606, 64.68119825274715, -48.624035119649626]),
        },
    ];
    for method in [DesignMethod::Variable, DesignMethod::Combined] {
        let r = slab.design_with_method(&d, method).unwrap();
        assert_eq!(r.strength_areas, Some(r.areas));
        assert!(r.areas.iter().sum::<f64>() < 31.);
        let v = slab.check(&d, r.areas).unwrap();
        assert!(v.passed());
        assert_eq!(v.cracks.unwrap().utilization, 0.);
    }
}
