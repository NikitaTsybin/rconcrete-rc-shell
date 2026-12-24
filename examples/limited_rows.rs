//! Чистый Капра–Мори. Проверяем, достаточно ли места в заданных рядах.
use rconcrete_rc_shell::{BarRow, Demand, DesignMethod, Forces, RowLayout, Settings, Shell};

fn main() -> Result<(), String> {
    let slab = Shell::plate(300., Settings::default());
    let mx = |v| Forces {
        n: [0.; 3],
        m: [v, 0., 0.],
    };
    let d = [Demand {
        id: 21,
        design: mx(130.),
        design_long: mx(75.),
        normative: mx(100.),
        normative_long: mx(60.),
    }];
    let row = |cover_mm, area_cm2| BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: Some(16.),
    };
    let mut limits: RowLayout = [35., 45., 45., 35.].map(|z| vec![row(z, 6.)]);
    // Сначала разрешён только один ряд на группу. При отказе разрешаем
    // дополнительный ряд X−, не меняя ограничений остальных групп.
    let solve =
        |plan: &RowLayout| slab.design_rows_with_method(&d, plan, [None; 4], DesignMethod::Angular);
    let result = match solve(&limits) {
        Ok(r) => r,
        Err(reason) => {
            println!("Первый вариант. {reason}");
            limits[0].push(row(80., 16.));
            solve(&limits)?
        }
    };
    Shell::require_strength_rows(&result.strength, &result.rows)?;
    let v = slab.check_rows(&d, &result.rows)?;
    if !v.passed() {
        return Err(format!("Повторная проверка не пройдена: {v:?}"));
    }
    for b in &result.rows[0] {
        println!(
            "X−, привязка {:.0} мм, принято {:.2} см²/м",
            b.cover_mm, b.area_cm2
        );
    }
    Ok(())
}
