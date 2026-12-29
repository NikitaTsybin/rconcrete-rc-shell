use rconcrete_rc_shell::{
    layered::oriented::{GroupPlan, Layer},
    ConcreteFactors, Demand, Forces, Settings, Shell,
};
fn main() -> Result<(), String> {
    let rows: Vec<Layer> =
        serde_json::from_str(include_str!("grouped_wall.json")).map_err(|e| e.to_string())?;
    let shell = Shell::wall(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            wall_height_mm: Some(3600.),
            wall_length_factor: 0.4,
            concrete_factors: ConcreteFactors {
                gamma_b3: 0.85,
                ..Default::default()
            },
            ..Default::default()
        },
        3.6,
        1.44,
    );
    let plan = GroupPlan::new(&shell, &rows)?;
    let loads = [Demand {
        id: 1,
        design: Forces {
            n: [35., -500., 25.],
            m: [85., 165., 8.],
        },
        design_long: Forces {
            n: [12., -300., 20.],
            m: [67., 138., 6.],
        },
        normative: Forces::default(),
        normative_long: Forces::default(),
    }];
    let d = plan.design_strength(&loads)?;
    for g in plan.groups() {
        println!(
            "Группа {} · ряды {:?} · {:.4} см²/м на ряд",
            g.id, g.layer_ids, d.areas[&g.id]
        );
    }
    println!(
        "Сумма по физическим рядам {:.4} см²/м, проб {}",
        d.total_cm2, d.trials
    );
    let x: Vec<_> = d.areas.values().copied().collect();
    plan.check_strength(&loads, &x)?;
    for i in 0..x.len() {
        let mut smaller = x.clone();
        smaller[i] -= 0.01;
        println!(
            "Уменьшение на 0,01 см²/м в каждом ряду группы {}. Проходит ПС1 — {}",
            plan.groups()[i].id,
            plan.check_strength(&loads, &smaller).is_ok()
        );
    }
    Ok(())
}
