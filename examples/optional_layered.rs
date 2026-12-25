//! Полосовой подбор и два независимых решения пользователя о проверке и доборе.
use rconcrete_rc_shell::*;

fn main() -> Result<(), String> {
    let shell = Shell::plate(
        160.,
        Settings {
            diameter_mm: 16.,
            asbx: 30.,
            astx: 30.,
            asby: 50.,
            asty: 50.,
            ..Settings::default()
        },
    );
    let load = |k: f64| Forces {
        n: [26.26, -38.20, -83.53].map(|x| x * k),
        m: [18.80, -49.79, -29.02].map(|x| x * k),
    };
    let demands = [Demand {
        id: 1,
        design: load(1.),
        design_long: load(0.8),
        normative: load(0.85),
        normative_long: load(0.65),
    }];
    let limits = std::array::from_fn(|i| {
        vec![BarRow {
            cover_mm: if i < 2 { 30. } else { 50. },
            area_cm2: 50.,
            diameter_mm: Some(16.),
        }]
    });
    let bg = [None; 4];
    let strip = shell.design_rows_with_background(&demands, &limits, bg)?;
    println!("Полосы, см²/м  {:.3?}", strip.verification.areas);
    println!("Предупреждения  {:?}", strip.verification.warnings);

    // Один слоистый контроль. При неизменных площадях сохраняем отчёт
    // исходного подбора, включая его разделение на прочность и добор.
    let change = shell.supplement_layered_strength_if_needed(
        &demands,
        &strip.rows,
        &limits,
        bg,
        DesignMethod::Combined,
    )?;
    println!("Потребовался добор: {}", change.is_some());
    let result = change.unwrap_or(strip);
    println!("Итог, см²/м  {:.3?}", result.verification.areas);
    Ok(())
}
