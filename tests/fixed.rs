use rconcrete_rc_shell::{Demand, Forces, Settings, Shell};

fn bend(mx: f64) -> Demand {
    let f = |v| Forces {
        n: [0.; 3],
        m: [v, 0., 0.],
    };
    Demand {
        id: 17,
        design: f(mx),
        design_long: f(mx * 0.5),
        normative: f(mx / 1.1),
        normative_long: f(mx * 0.5 / 1.1),
    }
}

#[test]
fn design_matches_independent_fixed_area_pass() {
    let shell = Shell::plate(200., Settings::default());
    let mut second = bend(-24.);
    second.id = 32;
    let cases = [bend(30.), second];
    let selected = shell.design(&cases).unwrap();
    let report = shell.check(&cases, selected.areas).unwrap();
    assert!(report.passed(), "{report:?}");
    assert_eq!(report.areas, selected.areas);
    let sls = report.cracks.unwrap();
    assert!((sls.crack_short - selected.crack_short).abs() < 1e-9);
    assert!((sls.crack_long - selected.crack_long).abs() < 1e-9);
}

#[test]
fn fixed_steel_is_not_rounded_or_increased() {
    let shell = Shell::plate(200., Settings::default());
    let given = [2.12345, 3., 4., 5.];
    let report = shell.check(&[bend(160.)], given).unwrap();
    assert_eq!(report.areas, given);
    assert!(!report.passed());
    assert_eq!(report.strength_failure.unwrap().combination, 17);
}

#[test]
fn crack_limit_can_fail_independently_of_strength() {
    let shell = Shell::plate(
        200.,
        Settings {
            acrcl: 0.001,
            acrcsh: 0.001,
            ..Default::default()
        },
    );
    let report = shell.check(&[bend(35.)], [10.; 4]).unwrap();
    assert!(!report.passed());
    assert!(report.strength_failure.is_none());
    let cracks = report.cracks.unwrap();
    assert!(cracks.utilization > 1.);
    assert_eq!(cracks.critical.unwrap().combination, 17);
}

#[test]
fn wall_length_correction_and_validation() {
    let wall = Shell::wall(200., Settings::default(), 3., 3.);
    let mut case = bend(0.);
    case.design.n[1] = -200.;
    let selected = wall.design(&[case]).unwrap();
    assert!(wall.check(&[case], selected.areas).unwrap().passed());
    case.design.n[1] = -1e7;
    assert!(wall.check(&[case], [5.; 4]).unwrap_err().contains("Ncr"));
    assert!(wall.design(&[case]).is_err());
}

#[test]
fn invalid_input_never_reports_success() {
    let shell = Shell::plate(200., Settings::default());
    assert!(shell.check(&[], [5.; 4]).is_err());
    assert!(shell.check(&[bend(0.)], [0.; 4]).is_err());
    assert!(shell.check(&[bend(0.)], [f64::NAN; 4]).is_err());
    assert!(shell.design(&[bend(f64::NAN)]).is_err());
    assert!(shell.check(&[bend(10.), bend(20.)], [5.; 4]).is_err());
    let below_min = shell.check(&[bend(0.)], [0.1; 4]).unwrap();
    assert!(!below_min.within_area_limits && !below_min.passed());
}
