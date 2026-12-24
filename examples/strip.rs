//! Проекции усилий на полосу. Угол отсчитывается от местной X.
use rconcrete_rc_shell::{Demand, Forces, Settings, Shell};
fn main() -> Result<(), String> {
    let s = Shell::plate(250., Settings::default());
    let d = Demand {
        id: 3,
        design: Forces {
            n: [-40., 28., 14.],
            m: [78., 21., 17.],
        },
        design_long: Forces::default(),
        normative: Forces::default(),
        normative_long: Forces::default(),
    };
    let areas = [10., 6., 9., 8.];
    for deg in [0_f64, 30., 45., 90., 135.] {
        let p = s.strip(d, areas, deg.to_radians())?;
        println!(
            "{deg:>3}°  N = {:>7.2} кН, M = {:>7.2} кН·м, площади граней {:.2?} см²",
            p.design[0], p.design[1], p.areas_cm2
        );
    }
    // Для фактической проверки всех направлений используем исходное сечение.
    let v = s.check(&[d], areas)?;
    println!("Прочность подтверждена: {}", v.strength_failure.is_none());
    Ok(())
}
