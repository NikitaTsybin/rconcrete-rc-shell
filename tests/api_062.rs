//! Старый клиент с полными литералами и исчерпывающей деструктуризацией.
use rconcrete_rc_shell::{Settings, Verification};

#[test]
fn settings_and_verification_062() {
    let s = Settings::default();
    let t = Settings {
        concrete: s.concrete,
        concrete_factors: s.concrete_factors,
        crack_path: s.crack_path,
        steel: s.steel,
        asbx: s.asbx,
        asby: s.asby,
        astx: s.astx,
        asty: s.asty,
        diameter_mm: s.diameter_mm,
        minimum_percent: s.minimum_percent,
        maximum_percent: s.maximum_percent,
        acrcl: s.acrcl,
        acrcsh: s.acrcsh,
        wall_height: s.wall_height,
        wall_eccentricity: s.wall_eccentricity,
        wall_height_mm: s.wall_height_mm,
        wall_length_factor: s.wall_length_factor,
        wall_length_from_analysis: s.wall_length_from_analysis,
    };
    assert_eq!(
        serde_json::from_str::<Settings>(&serde_json::to_string(&t).unwrap()).unwrap(),
        s
    );
    let Verification {
        warnings,
        areas,
        strength_failure,
        cracks,
        within_area_limits,
        wall_effects,
    } = Verification {
        warnings: Vec::new(),
        areas: [10.; 4],
        strength_failure: None,
        cracks: Ok(Default::default()),
        within_area_limits: true,
        wall_effects: Vec::new(),
    };
    assert!(
        warnings.is_empty()
            && areas == [10.; 4]
            && strength_failure.is_none()
            && cracks.is_ok()
            && within_area_limits
            && wall_effects.is_empty()
    );
}
