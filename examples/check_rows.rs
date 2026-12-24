//! Проверка двух готовых раскладок. Здесь площадь каждого ряда задана точно.
use rconcrete_rc_shell::{BarRow, Demand, Forces, RowLayout, Settings, Shell};
fn main() -> Result<(), String> {
    let slab = Shell::plate(
        320.,
        Settings {
            concrete: 5,
            ..Default::default()
        },
    );
    let moment = |mx| Forces {
        n: [0.; 3],
        m: [mx, 22., 10.],
    };
    let d = [Demand {
        id: 17,
        design: moment(175.),
        design_long: moment(120.),
        normative: moment(138.),
        normative_long: moment(98.),
    }];
    let bar = |cover_mm, area_cm2, d| BarRow {
        cover_mm,
        area_cm2,
        diameter_mm: Some(d),
    };
    let mut rows: RowLayout = [
        vec![bar(35., 8.04, 16.)],
        vec![bar(41., 6., 14.)],
        vec![bar(56., 8., 16.)],
        vec![bar(62., 6., 14.)],
    ];
    for step in 1..=2 {
        if step == 2 {
            rows[0].push(bar(82., 16.08, 16.));
        }
        // Err означает, что проверку не удалось выполнить. Ok ещё не означает успех.
        let checked = slab.check_rows(&d, &rows)?;
        println!(
            "Вариант {step}. Площади {:.2?} см²/м. Проверка пройдена: {}",
            checked.areas,
            checked.passed()
        );
        if let Some(q) = checked.strength_failure {
            println!(
                "Прочность не подтверждена. Сочетание {}, угол {:.2}°",
                q.combination,
                q.angle_rad.to_degrees()
            );
        }
        match checked.cracks {
            Ok(c) => println!(
                "Раскрытие {:.3} / {:.3} мм, использование {:.3}",
                c.crack_long, c.crack_short, c.utilization
            ),
            Err(reason) => println!("Не удалось проверить раскрытие. {reason}"),
        }
    }
    Ok(())
}
