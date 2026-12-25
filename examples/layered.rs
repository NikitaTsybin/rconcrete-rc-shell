//! Слоистая модель плиты. По два ряда у каждой грани по X и Y.
use rconcrete_rc_shell::{layered, BarRow, Demand, Forces, RowLayout, Settings, Shell};

fn main() -> Result<(), String> {
    let shell = Shell::plate(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            minimum_percent: 0.1,
            ..Settings::default()
        },
    );
    let limits: RowLayout = std::array::from_fn(|i| {
        let cover = if i < 2 { 30. } else { 50. };
        vec![
            BarRow {
                cover_mm: cover,
                area_cm2: 5.,
                diameter_mm: Some(16.),
            },
            BarRow {
                cover_mm: cover + 40.,
                area_cm2: 40.,
                diameter_mm: Some(20.),
            },
        ]
    });
    let load = |k: f64| Forces {
        n: [850. * k, 120. * k, 70. * k],
        m: [35. * k, -18. * k, 12. * k],
    };
    let d = Demand {
        id: 1,
        design: load(1.),
        design_long: load(0.7),
        normative: load(0.8),
        normative_long: load(0.55),
    };
    let result = layered::design(shell, &[d], &limits, [None; 4])?;
    for (name, group) in ["X−", "X+", "Y−", "Y+"].iter().zip(&result.rows) {
        for row in group {
            println!(
                "{name}, отступ {:.0} мм, As = {:.2} см²/м",
                row.cover_mm, row.area_cm2
            );
        }
    }
    let section = layered::Section::new(&shell, &result.rows)?;
    let check = section.check(d)?;
    if !check.passed() {
        return Err("Проверка итоговых рядов не пройдена".into());
    }
    if let Some(crack) = check.service.crack_full {
        println!(
            "При полном нормативном воздействии трещина образуется при λ = {:.4}",
            crack.lambda
        );
    }
    println!(
        "Раскрытие длительное {:.4} мм, кратковременное {:.4} мм",
        result.long_mm, result.short_mm
    );
    Ok(())
}
