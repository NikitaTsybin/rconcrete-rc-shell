use rconcrete_rc_shell::layered::*;
use serde_json::Value;

fn validate(section: &Section, stage: Stage, load: Load, factor: f64, state: &Solution) {
    let actual = section.resultants(state.q, stage);
    for (got, goal) in actual
        .n
        .into_iter()
        .chain(actual.m)
        .zip(load.n.into_iter().chain(load.m))
    {
        assert!((got - factor * goal).abs() < 2e-6);
    }
}

fn bar(cover_mm: f64, area_cm2: f64) -> BarRow {
    BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: None,
    }
}

#[test]
fn concrete_limit_precedes_nonconvergence() {
    for mode in [Displacement::Full, Displacement::Scalar] {
        displacement(mode);
        concrete_limit(mode);
    }
}
fn concrete_limit(mode: Displacement) {
    let c: Value =
        serde_json::from_str(include_str!("../audit_solver/section_3100002.json")).unwrap();
    let shell = Shell::plate(
        600.,
        Settings {
            concrete: 6,
            ..Default::default()
        },
    );
    let rows = std::array::from_fn(|i| {
        let v = &c["rows"][i][0];
        vec![bar(v[0].as_f64().unwrap(), v[1].as_f64().unwrap())]
    });
    let section = Section::new(&shell, &rows).unwrap();
    for (key, stage, expected, angle) in [
        ("d", Stage::Design, 0.9872748814, 54.49964),
        ("dl", Stage::Sustained, 0.9904588348, 57.87714),
    ] {
        let load: Load = serde_json::from_value(c[key].clone()).unwrap();
        let long = stage == Stage::Sustained;
        let report = section.strength_report(load, long).unwrap();
        if mode == Displacement::Scalar && long {
            let StrengthReport::Equilibrium(s) = report else {
                panic!()
            };
            assert!(s.compression_exceeded && s.steel_exceeded && !s.passed());
            validate(&section, stage, load, 1., &s);
            continue;
        }
        let StrengthReport::Exhausted(limit) = report else {
            panic!()
        };
        let (expected, angle) = if mode == Displacement::Scalar {
            (0.9925342045, 55.2999016)
        } else {
            (expected, angle)
        };
        assert!((limit.lambda - expected).abs() < 1e-7);
        assert!(limit.utilization() > 1. && limit.upper_lambda <= 1.);
        assert!(limit.admissible.passed() && limit.exceeded.compression_exceeded);
        assert!(limit.upper_lambda >= limit.lambda && limit.upper_lambda - limit.lambda < 1e-8);
        let Governing::Concrete { face, angle_rad } = limit.governing else {
            panic!()
        };
        assert_eq!(face, -1);
        assert!((angle_rad.to_degrees() - angle).abs() < 0.001);
        validate(&section, stage, load, limit.lambda, &limit.admissible);
        validate(&section, stage, load, limit.upper_lambda, &limit.exceeded);
        assert!(section
            .strength(load, long)
            .unwrap_err()
            .contains("сжатие бетона"));
        let reduced = Load {
            n: load.n.map(|x| x * 0.992),
            m: load.m.map(|x| x * 0.992),
        };
        let s = section.strength(reduced, long).unwrap();
        assert_eq!(s.compression_exceeded, 0.992 > limit.lambda);
        validate(&section, stage, reduced, 1., &s);
    }
}

#[test]
fn steel_limit_identifies_physical_row() {
    // Случай 1100078, два ряда у нижней грани X.
    let shell = Shell::plate(
        800.,
        Settings {
            concrete: 6,
            ..Default::default()
        },
    );
    let section = Section::new(
        &shell,
        &[
            vec![bar(39., 10.178760197630929), bar(79., 19.00663555421825)],
            vec![bar(60., 31.41592653589793)],
            vec![bar(65., 12.723450247038661)],
            vec![bar(90., 8.042477193189871)],
        ],
    )
    .unwrap();
    let load = Load {
        n: [1767.1503105064833, -1154.00047407221, -1332.537229203377],
        m: [0.; 3],
    };
    let StrengthReport::Exhausted(limit) = section.strength_report(load, false).unwrap() else {
        panic!()
    };
    assert!(matches!(
        limit.governing,
        Governing::Steel { group: 0, index: 0 }
    ));
    assert!((section.rows()[0].strain(limit.exceeded.q).abs() - 25.).abs() < 1e-5);
    assert!(limit.admissible.passed() && limit.exceeded.steel_exceeded);
    validate(
        &section,
        Stage::Design,
        load,
        limit.lambda,
        &limit.admissible,
    );
    validate(
        &section,
        Stage::Design,
        load,
        limit.upper_lambda,
        &limit.exceeded,
    );
}

#[test]
fn recovers_at_actual_load_without_accepting_a_reduced_load() {
    // Случай 1100857.
    let shell = Shell::plate(800., Settings::default());
    let rows = [
        bar(52.5, 24.54369260617026),
        bar(46., 40.21238596594935),
        bar(48., 7.696902001294993),
        bar(67., 19.00663555421825),
    ]
    .map(|r| vec![r]);
    let section = Section::new(&shell, &rows).unwrap();
    let load = Load {
        n: [898.8061697602488, 639.0224957146443, -237.4786469188332],
        m: [-0.2670955752417052, 5.02921495194217, 39.495251927485185],
    };
    let s = section.strength(load, true).unwrap();
    assert!(s.passed());
    validate(&section, Stage::Sustained, load, 1., &s);
    assert!(section.strength(Load::default(), false).unwrap().passed());
    assert!(section
        .strength_report(
            Load {
                n: [f64::NAN; 3],
                ..load
            },
            false
        )
        .is_err());
}
