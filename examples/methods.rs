//! Четыре метода подбора и две разные проверки одной раскладки.
use rconcrete_rc_shell::{
    BarRow, Demand, DesignMethod::*, Forces, RowLayout, Settings, Shell, WoodRule,
};
fn main() -> Result<(), String> {
    let s = Shell::plate(
        300.,
        Settings {
            concrete: 4,
            ..Default::default()
        },
    );
    let d = [Demand {
        id: 1,
        design: Forces {
            n: [75., -65., 72.],
            m: [95., -34., 53.],
        },
        design_long: Forces {
            n: [52., -41., 43.],
            m: [58., -23., 26.],
        },
        normative: Forces {
            n: [60., -52., 58.],
            m: [76., -27., 42.],
        },
        normative_long: Forces {
            n: [42., -33., 34.],
            m: [46., -18., 21.],
        },
    }];
    for method in [Classic, Variable, Angular, Combined] {
        let cell = match s.design_with_method(&d, method) {
            Ok(cell) => cell,
            Err(e) => {
                println!("{method:?}. Подбор не завершён. {e}");
                continue;
            }
        };
        let a = cell.areas;
        let v = s.check(&d, a)?;
        println!(
            "{method:?}. Площади {:.2?} см²/м. Проверка Капра–Мори и раскрытия: {}",
            a,
            v.passed()
        );
        if let Some(q) = v.strength_failure {
            println!("Угол отказа {:.2}°", q.angle_rad.to_degrees());
        }
        // Условия Вуда по прочности проверяются отдельно от угловой проверки.
        let cfg = s.settings;
        let covers = [cfg.asbx, cfg.astx, cfg.asby, cfg.asty];
        let rows: RowLayout = std::array::from_fn(|i| {
            vec![BarRow {
                cover_mm: covers[i],
                area_cm2: a[i],
                diameter_mm: None,
            }]
        });
        for rule in [WoodRule::Classic, WoodRule::Variable] {
            match s.wood_limit(&d, &rows, rule)? {
                Some(q) => println!(
                    "  Вуд {rule:?}. Проходит: {}, K для проверенного состояния: {:?}",
                    q.passed(),
                    q.k
                ),
                None => println!("  Расчётные усилия отсутствуют"),
            }
        }
    }
    Ok(())
}
