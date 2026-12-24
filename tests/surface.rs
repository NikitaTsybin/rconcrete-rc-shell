use rconcrete_rc_shell::{
    Combination, DesignJob, Forces, Group, Input, Method, Progress, Settings, Wall,
};
use std::sync::{atomic::AtomicBool, Arc};
#[test]
fn separate_wall_sections_cannot_overwrite_the_same_surface() {
    let group = |id: u64, surface: usize| Group {
        id,
        h: 300.,
        settings: Settings::default(),
        displays: vec![id as usize - 1],
        wall: Some(Wall {
            surface,
            height_m: 4.25,
            effective_m: 3.4,
        }),
    };
    let job = |second| {
        DesignJob::new(
            Input {
                method: Method::Ndm,
                groups: vec![group(1, 76), group(2, second)],
                cases: [(1, vec![Forces::default(); 2])].into_iter().collect(),
                combinations: vec![Combination {
                    id: 1,
                    design: vec![(1, 1.)],
                    design_long: vec![],
                    normative: vec![],
                    normative_long: vec![],
                }],
                display_count: 2,
                nonlinear_offset: None,
                second_order: Some(false),
            },
            Arc::new(Progress::default()),
            Arc::new(AtomicBool::new(false)),
        )
    };
    assert!(job(76)
        .err()
        .unwrap()
        .contains("Повторный индекс поверхности стены 76"));
    assert!(job(77).is_ok());
}
