//! Стена с двумя горизонтальными рядами на каждой грани. Местная Y направлена вверх.
mod common;
use common::{load, report, row};
use rconcrete_rc_shell::{Settings, Shell};
fn main() -> Result<(), String> {
    let height = 4.25; // м
    let wall = Shell::wall(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            ..Default::default()
        },
        height,
        0.8 * height,
    );
    // Первый горизонтальный ряд ограничен Ø16 с шагом 100 мм.
    let cap = std::f64::consts::PI * 16. * 16. / 4. * 10. / 100.;
    let limits = [
        vec![row(48., cap, 16.), row(98., f64::INFINITY, 28.)],
        vec![row(48., cap, 16.), row(98., f64::INFINITY, 28.)],
        vec![row(70., f64::INFINITY, 28.)],
        vec![row(70., f64::INFINITY, 28.)],
    ];
    // Исходные усилия первого порядка. Отрицательная Ny означает сжатие.
    let d = [load(
        7,
        [
            ([52., -1050., 85.], [258., 127., 26.]),
            ([35., -805., 61.], [183., 82., 16.]),
            ([42., -850., 68.], [204., 102., 20.]),
            ([27., -640., 47.], [142., 64., 13.]),
        ],
    )];
    let selected = wall.design_rows(&d, &limits)?;
    report(&wall, &d, &selected)?;
    for e in &selected.verification.wall_effects {
        let duration = if e.long_term {
            "длительное"
        } else {
            "полное"
        };
        println!(
            "Сочетание {}, {duration}. Ncr = {:.1} кН/м, η = {:.4}, My = {:.2} → {:.2} кН·м/м",
            e.combination, e.ncr_kn_m, e.eta, e.m0_kn_m_per_m, e.my_kn_m_per_m
        );
    }
    Ok(())
}
