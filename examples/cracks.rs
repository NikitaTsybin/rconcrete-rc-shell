//! Добор по раскрытию для сжатой стены. Сравниваем раскладки до и после добора.
use rconcrete_rc_shell::{Demand, Forces, Settings, Shell};
fn main() -> Result<(), String> {
    let s = Shell::wall(
        220.,
        Settings {
            acrcl: 0.15,
            acrcsh: 0.2,
            ..Default::default()
        },
        3.,
        2.5,
    );
    let full = Forces {
        n: [0., -120., 10.],
        m: [2., 60., 1.],
    };
    let service = Forces {
        n: full.n.map(|x| x / 1.1),
        m: full.m.map(|x| x / 1.1),
    };
    let d = [Demand {
        id: 9,
        design: full,
        design_long: full,
        normative: service,
        normative_long: service,
    }];
    let result = s.design(&d)?;
    let before = result.strength_areas.ok_or("Нет результата по прочности")?;
    for (label, a) in [("До добора", before), ("После добора", result.areas)] {
        let check = s.check(&d, a)?;
        let c = check.cracks?;
        println!("{label}. Площади {:.2?} см²/м", a);
        println!(
            "Длительное {:.4} мм, непродолжительное {:.4} мм, использование по раскрытию {:.3}",
            c.crack_long, c.crack_short, c.utilization
        );
        if let Some(q) = c.critical {
            println!(
                "Определяющее сочетание {}, угол {:.2}°",
                q.combination,
                q.angle_rad.to_degrees()
            );
        }
    }
    Ok(())
}
