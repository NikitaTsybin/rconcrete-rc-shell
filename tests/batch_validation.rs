use rconcrete_rc_shell::{run, Combination, DesignJob, Forces, Group, Input, Method, Settings};

fn batch() -> Input {
    let group = |id, displays| Group {
        id,
        displays,
        h: 220.,
        settings: Settings::default(),
        wall: None,
    };
    let combination = |id, factor| Combination {
        id,
        design: vec![(1, factor)],
        design_long: vec![],
        normative: vec![(1, 1.)],
        normative_long: vec![],
    };
    let f = Forces {
        n: [0.; 3],
        m: [32., 7., 6.],
    };
    Input {
        method: Method::Ndm,
        display_count: 3,
        groups: vec![group(100, vec![2, 0]), group(101, vec![1])],
        cases: [(1, vec![f; 3])].into_iter().collect(),
        combinations: vec![combination(51, 1.2), combination(9, 1.1)],
        nonlinear_offset: None,
        second_order: Some(false),
    }
}

fn rejected(input: Input, reason: &str) {
    let job = DesignJob::new(input.clone(), Default::default(), Default::default());
    assert_eq!(job.err().as_deref(), Some(reason));
    let out = run(input, Default::default(), Default::default());
    assert_eq!(out.err().as_deref(), Some(reason));
}

#[test]
fn missing_display_is_rejected_before_solving() {
    for skip in 0..3 {
        let mut input = batch();
        for group in &mut input.groups {
            group.displays.retain(|&i| i != skip);
        }
        input.groups.retain(|g| !g.displays.is_empty());
        rejected(
            input,
            &format!("Индекс сечения {skip} не назначен ни одной группе"),
        );
    }
}

#[test]
fn duplicate_combination_fails_even_with_different_weights() {
    let mut input = batch();
    let mut other = input.combinations[0].clone();
    other.design[0].1 = 3.8;
    input.combinations.push(other);
    let error = "Повторный номер сочетания 51";
    assert_eq!(input.section(0).err().as_deref(), Some(error));
    rejected(input, error);
}

#[test]
fn repeated_display_does_not_compensate_for_a_missing_one() {
    let mut input = batch();
    input.groups[1].displays = vec![2];
    rejected(input, "Повторный индекс сечения 2");
}

#[test]
fn complete_unordered_batch_keeps_aliases_and_combination_order() {
    let input = batch();
    let (_, loads) = input.section(0).unwrap();
    assert_eq!(loads.iter().map(|d| d.id).collect::<Vec<_>>(), [51, 9]);
    let out = run(input, Default::default(), Default::default()).unwrap();
    assert!(out.errors.is_empty(), "{:?}", out.errors);
    assert_eq!(out.physical_count, 2);
    assert_eq!(out.cells.len(), 3);
    assert!(out.cells.iter().all(|c| c.verified && c.service_verified));
    assert_eq!(out.cells[0].areas, out.cells[2].areas);
}
