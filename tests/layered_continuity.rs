//! Минимальные поднаборы расчётных сочетаний, воспроизводящие смену траектории
//! при возмущении My. Без нормативных нагрузок, чтобы изолировать ПС1.
use rconcrete_rc_shell::layered::*;
use rconcrete_rc_shell::{Background, ConcreteFactors};

fn row(cover_mm: f64, diameter_mm: f64, area_cm2: f64) -> BarRow {
    BarRow {
        cover_mm,
        diameter_mm: Some(diameter_mm),
        area_cm2,
    }
}
fn solve(
    shell: Shell,
    limits: RowLayout,
    bg: Option<Background>,
    inputs: &[(u64, [f64; 6], [f64; 6])],
    cap: f64,
    delta: f64,
) -> [f64; 4] {
    let forces = |v: &[f64; 6]| {
        let a = |i: usize| v[i] * 9.80665;
        let h = shell.thickness_mm / 1000.;
        Load {
            n: [a(0) * h, a(1) * h, a(2) * h],
            m: [a(3), a(4) + delta, a(5)],
        }
    };
    let loads: Vec<_> = inputs
        .iter()
        .map(|(id, f, g)| Demand {
            id: *id,
            design: forces(f),
            design_long: forces(g),
            normative: Load::default(),
            normative_long: Load::default(),
        })
        .collect();
    let r = design(shell, &loads, &limits, [bg; 4]).unwrap();
    assert!(shell
        .check_layered_strength_rows(&loads, &r.rows)
        .unwrap()
        .is_none());
    let a = r.rows.map(|g| g.iter().map(|r| r.area_cm2).sum::<f64>());
    assert!(a.iter().sum::<f64>() < cap, "{a:?}");
    a
}

fn check(
    shell: Shell,
    limits: RowLayout,
    bg: Option<Background>,
    inputs: &[(u64, [f64; 6], [f64; 6])],
    [full_cap, scalar_cap]: [f64; 2],
    max_change: f64,
) {
    // Расход по разным моделям может отличаться. Допуск на изменение
    // площади при возмущении My одинаков для Full и Scalar.
    for (mode, bound) in [
        (Displacement::Full, full_cap),
        (Displacement::Scalar, scalar_cap),
    ] {
        displacement(mode);
        let solve = |delta| solve(shell, limits.clone(), bg, inputs, bound, delta);
        let a = solve(0.);
        for delta in [-1e-10, 1e-10] {
            let b = solve(delta);
            assert!(
                (0..4).all(|j| (a[j] - b[j]).abs() < max_change),
                "{mode:?} {delta}: {a:?} -> {b:?}"
            );
        }
    }
}

fn wall() -> (Shell, RowLayout) {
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
    let limits = std::array::from_fn(|i| {
        if i < 2 {
            vec![
                row(48., 16., std::f64::consts::PI * 6.4),
                row(98., 28., f64::INFINITY),
            ]
        } else {
            vec![row(70., 28., f64::INFINITY)]
        }
    });
    (shell, limits)
}

#[test]
fn competing_compressed_wall_loads() {
    let (shell, limits) = wall();
    check(
        shell,
        limits,
        None,
        &[
            (
                69338,
                [-650.92, -250.25, 631.74, -0.78812, -3.3344, 0.44824],
                [-586.99, -221., 557.93, -0.69406, -2.9703, 0.41902],
            ),
            (
                69340,
                [-660.23, -252.3, 618.39, -0.04934, -1.8615, 0.55746],
                [-595.21, -222.82, 546.29, -0.03488, -1.6542, 0.51905],
            ),
        ],
        [27.4, 27.4],
        1e-4,
    )
}

fn plate() -> (Shell, RowLayout, Background) {
    let bg = Background {
        diameter_mm: 20.,
        area_cm2: std::f64::consts::PI * 4.,
    };
    let shell = Shell::plate(
        1100.,
        Settings {
            concrete: 5,
            steel: 0,
            minimum_percent: 1256. / 11000.,
            maximum_percent: Some(10.),
            asbx: 56.,
            astx: 72.,
            asby: 88.,
            asty: 44.,
            diameter_mm: 32.,
            ..Default::default()
        },
    );
    let limits = std::array::from_fn(|i| {
        let d = if i % 2 == 0 { 32. } else { 28. };
        vec![
            row(
                [56., 72., 88., 44.][i],
                d,
                bg.area_cm2 + std::f64::consts::PI * d * d / 50.,
            ),
            row([122., 128., 158., 100.][i], d, f64::INFINITY),
        ]
    });
    (shell, limits, bg)
}

#[test]
fn rejected_plate_trial_does_not_destabilize_redistribution() {
    let (shell, limits, bg) = plate();
    let long = [91.925, 130.97, 59.94, -58.224, 5.9926, 30.02];
    check(
        shell,
        limits,
        Some(bg),
        &[
            (
                18116,
                [100.55, 143.2, 65.222, -63.726, 6.5988, 32.695],
                long,
            ),
            (
                18126,
                [103.35, 144.18, 68.351, -69.496, 5.6442, 33.871],
                long,
            ),
            (
                18134,
                [99.658, 151.28, 61.328, -65.992, 10.855, 32.85],
                long,
            ),
        ],
        [96.6, 96.6],
        1e-4,
    )
}

// Для этих регрессий сохраняем тот же способ разбора десятичных чисел,
// что и при загрузке исходных таблиц, включая округление последних битов.
#[test]
fn wall_before_first_accepted_seed() {
    let (shell, limits) = wall();
    let pairs = serde_json::from_str::<[(u64,[f64;6],[f64;6]);2]>(r#"[
    [67688,[-325.37,-189.13,587.67,-0.01912,0.23545,0.48922],[-293.81,-167.65,521.04,-0.04432,0.13006,0.47511]],
    [67690,[-336.34,-186.34,578.71,0.49781,1.8465,0.41406],[-303.63,-165.16,513.24,0.42158,1.5853,0.40784]]
    ]"#).unwrap();
    check(shell, limits, None, &pairs, [46.1, 46.1], 1e-4)
}

#[test]
fn single_plate_case_near_strain_boundary() {
    let (shell, limits, bg) = plate();
    let pairs = serde_json::from_str::<[(u64,[f64;6],[f64;6]);1]>(r#"[
    [118171,[96.214,160.53,133.41,-81.399,-18.575,17.693],[85.609,145.55,118.75,-72.015,-15.905,15.363]]
    ]"#).unwrap();
    check(shell, limits, Some(bg), &pairs, [130.3, 131.0], 1e-3)
}

#[test]
fn stalled_joint_trial_near_convergence() {
    let (shell, limits, bg) = plate();
    let pairs = serde_json::from_str::<[(u64,[f64;6],[f64;6]);1]>(r#"[
    [105205,[107.56,277.16,188.25,-13.805,30.539,-4.823],[95.65,249.87,167.75,-12.399,27.396,-4.4297]]
    ]"#).unwrap();
    check(shell, limits, Some(bg), &pairs, [189.4, 190.0], 1e-3)
}

#[test]
fn return_past_three_trials_rejected_by_second_combination() {
    let (shell, limits, bg) = plate();
    let pairs = serde_json::from_str::<[(u64,[f64;6],[f64;6]);2]>(r#"[
    [24061,[3.0914,211.91,76.874,-42.317,-79.449,25.182],[4.7361,185.95,70.873,-33.09,-71.242,21.474]],
    [24064,[6.251,205.38,79.2,-40.028,-79.71,24.366],[4.7361,185.95,70.873,-33.09,-71.242,21.474]]
    ]"#).unwrap();
    check(shell, limits, Some(bg), &pairs, [93.7, 94.4], 1e-4)
}

#[test]
fn small_step_from_outside_keeps_searching_for_a_feasible_point() {
    for (mode, cap) in [(Displacement::Full, 134.10), (Displacement::Scalar, 135.5)] {
        displacement(mode);
        small_step(cap);
    }
}
fn small_step(cap: f64) {
    let (shell, mut limits, mut bg) = plate();
    let pairs = serde_json::from_str::<[(u64,[f64;6],[f64;6]);1]>(r#"[
    [96756,[100.69,122.18,158.77,-72.492,6.4723,6.2979],[89.635,111.33,141.52,-64.352,6.3975,5.2234]]
    ]"#).unwrap();
    // Сравниваем эквивалентные способы вычисления фона. Порядок
    // операций стенда С5 меняет последний бит относительно 4π.
    let first = (limits.clone(), bg);
    let area = |d: f64, step: f64| std::f64::consts::PI * d * d / 4. * 10. / step;
    bg.area_cm2 = area(20., 250.);
    for (i, rows) in limits.iter_mut().enumerate() {
        rows[0].area_cm2 = bg.area_cm2 + area(if i % 2 == 0 { 32. } else { 28. }, 125.);
    }
    // У почти равноценных минимумов шаг может перераспределять площадь
    // между группами. Ограничиваем их полный размах порогом серии С5
    // (0,01 см²/м), а изменение целевой функции — точностью шага поиска.
    let mut lo = [f64::INFINITY; 5];
    let mut hi = [f64::NEG_INFINITY; 5];
    for (limits, bg) in [first, (limits, bg)] {
        for delta in [0., -1e-10, 1e-10, -2e-10, 2e-10, -5e-10, 5e-10] {
            let a = solve(shell, limits.clone(), Some(bg), &pairs, cap, delta);
            for (j, value) in a.into_iter().chain([a.iter().sum::<f64>()]).enumerate() {
                lo[j] = lo[j].min(value);
                hi[j] = hi[j].max(value);
            }
        }
    }
    assert!(hi[4] - lo[4] < 1e-4, "Σ {lo:?} .. {hi:?}");
    assert!((0..4).all(|j| hi[j] - lo[j] < 0.01), "{lo:?} .. {hi:?}");
}
