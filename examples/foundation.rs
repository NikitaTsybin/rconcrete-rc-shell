//! Фундаментная плита. Фоновая сетка и ограничение первого ряда по каждой грани.
mod common;
use common::{load, report, row};
use rconcrete_rc_shell::{Background, Settings, Shell};
fn mesh(d: f64, step: f64) -> f64 {
    // Площадь в см² на метр ширины.
    std::f64::consts::PI * d * d / 4. * (1000. / step) / 100.
}
fn main() -> Result<(), String> {
    let slab = Shell::plate(
        1100.,
        Settings {
            concrete: 5,
            steel: 0,
            ..Default::default()
        },
    );
    let minimum = mesh(20., 250.);
    let bg = [Some(Background {
        area_cm2: minimum,
        diameter_mm: 20.,
    }); 4];
    let lower = minimum + mesh(32., 125.);
    let upper = minimum + mesh(28., 125.);
    // При площади сверх фона диаметр для трещин берётся из соответствующего ряда.
    let limits = [
        vec![row(56., lower, 32.), row(122., f64::INFINITY, 32.)],
        vec![row(72., upper, 28.), row(128., f64::INFINITY, 28.)],
        vec![row(88., lower, 32.), row(158., f64::INFINITY, 32.)],
        vec![row(44., upper, 28.), row(100., f64::INFINITY, 28.)],
    ];
    // Синтетические усилия для демонстрации перехода на второй ряд.
    let d = [load(
        101,
        [
            ([-280., -190., 35.], [4300., 1750., 210.]),
            ([-185., -150., 20.], [2950., 1020., 130.]),
            ([-225., -155., 28.], [3370., 1390., 160.]),
            ([-150., -120., 16.], [2310., 815., 98.]),
        ],
    )];
    let result = slab.design_rows_with_background(&d, &limits, bg)?;
    println!("Фон {minimum:.3}, пределы первого ряда снизу {lower:.3}, сверху {upper:.3} см²/м");
    report(&slab, &d, &result)
}
