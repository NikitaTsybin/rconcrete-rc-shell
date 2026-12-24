//! Общие функции примеров. Усилия относятся к полосе шириной один метр.
use rconcrete_rc_shell::{BarRow, Demand, Forces, RowDesign, Shell};

pub fn row(cover_mm: f64, area_cm2: f64, diameter_mm: f64) -> BarRow {
    BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: Some(diameter_mm),
    }
}

/// Повторяем проверку без подбора и печатаем каждый фактический ряд.
pub fn report(shell: &Shell, loads: &[Demand], result: &RowDesign) -> Result<(), String> {
    Shell::require_strength_rows(&result.strength, &result.rows)?;
    let checked = shell.check_rows(loads, &result.rows)?;
    if !checked.passed() {
        return Err(format!("Повторная проверка не пройдена: {checked:?}"));
    }
    println!("Ряд   Привязка, мм    Прочность    Добор    Итого, см²/м");
    for (g, (before, after)) in result.strength.iter().zip(&result.rows).enumerate() {
        let axis = if g < 2 { 'X' } else { 'Y' };
        for (j, b) in after.iter().enumerate() {
            let initial = before.get(j).map_or(0., |p| p.area_cm2);
            let layer = 1 + g % 2 + 2 * j;
            println!(
                "A{axis}{layer} {:>12.1} {:>12.3} {:>9.3} {:>9.3}",
                b.cover_mm,
                initial,
                b.area_cm2 - initial,
                b.area_cm2
            );
        }
    }
    let c = checked.cracks?;
    println!(
        "Раскрытие, мм. Длительное {:.4}, непродолжительное {:.4}",
        c.crack_long, c.crack_short
    );
    if let Some(q) = c.critical {
        println!(
            "По раскрытию определяет сочетание {}, угол {:.2}°",
            q.combination,
            q.angle_rad.to_degrees()
        );
    }
    Ok(())
}

/// В учебных данных задаём каждое из четырёх состояний явно.
pub fn load(id: u64, states: [([f64; 3], [f64; 3]); 4]) -> Demand {
    let [design, design_long, normative, normative_long] = states.map(|(n, m)| Forces { n, m });
    Demand {
        id,
        design,
        design_long,
        normative,
        normative_long,
    }
}
