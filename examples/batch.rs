//! Подбор для двух физических точек по двум загружениям с разными коэффициентами.
use rconcrete_rc_shell::{run, Combination, Forces, Group, Input, Method, Settings, Wall};
use std::collections::BTreeMap;

fn main() -> Result<(), String> {
    let input = Input {
        method: Method::Ndm,
        display_count: 2,
        nonlinear_offset: None,
        second_order: Some(false),
        groups: vec![
            Group {
                id: 100,
                displays: vec![0],
                h: 220.,
                settings: Settings::default(),
                wall: None,
            },
            Group {
                id: 101,
                displays: vec![1],
                h: 300.,
                settings: Settings {
                    wall_height: true,
                    ..Default::default()
                },
                wall: Some(Wall {
                    surface: 7,
                    height_m: 4.,
                    effective_m: 3.2,
                }),
            },
        ],
        // В каждом векторе индекс 0 соответствует плите, индекс 1 — стене.
        cases: BTreeMap::from([
            (
                1,
                vec![
                    Forces {
                        n: [0.; 3],
                        m: [32., 7., 6.],
                    },
                    Forces {
                        n: [0., -610., 17.],
                        m: [8., 45., 2.],
                    },
                ],
            ),
            (
                2,
                vec![
                    Forces {
                        n: [0.; 3],
                        m: [14., 4., 3.],
                    },
                    Forces {
                        n: [0., -140., 7.],
                        m: [4., 17., 1.],
                    },
                ],
            ),
        ]),
        combinations: vec![Combination {
            id: 51,
            design: vec![(1, 1.1), (2, 1.2)],
            design_long: vec![(1, 1.1)],
            normative: vec![(1, 1.), (2, 1.)],
            normative_long: vec![(1, 1.)],
        }],
    };
    // Извлекаем стену для отдельной проверки того же сочетания.
    let (wall, d) = input.section(1)?;
    let result = run(input, Default::default(), Default::default())?;
    if !result.errors.is_empty() {
        return Err(format!("Ошибки при подборе: {:?}", result.errors));
    }
    for (index, c) in result.cells.iter().enumerate() {
        if !(c.verified && c.service_verified) {
            return Err(format!("Индекс {index}. {}", c.diagnostic));
        }
        println!("Индекс {index}. Площади {:.2?} см²/м", c.areas);
    }
    if !wall.check(&d, result.cells[1].areas)?.passed() {
        return Err("Проверка стены не пройдена".into());
    }
    Ok(())
}
