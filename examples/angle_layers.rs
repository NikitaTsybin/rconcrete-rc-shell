use rconcrete_rc_shell::layered::{
    oriented::{Layer, OrientedSection},
    Load, Settings, Shell, Stage,
};
fn main() -> Result<(), String> {
    let shell = Shell::plate(
        300.,
        Settings {
            concrete: 5,
            steel: 0,
            ..Default::default()
        },
    );
    let mut rows: Vec<Layer> =
        serde_json::from_str(include_str!("angle_layers.json")).map_err(|e| e.to_string())?;
    let section = OrientedSection::new(&shell, &rows)?;
    println!("Угол полосы, проекции рядов в см²/м и координаты осей в мм");
    for theta in [0., 90., 30., 120.] {
        print!("{theta:3}°");
        for r in section.project(theta)? {
            print!("    №{} {:.3} ({:+.1})", r.id, r.area_cm2, r.z_mm);
        }
        println!();
    }
    let load = Load {
        n: [-400., -300., 50.],
        m: [18., -10., 3.],
    };
    let result = section.strength(load, false)?;
    println!(
        "Слоистая ПС1, проверка деформаций {}. Остаток {:.3e}",
        result.passed(),
        result.residual
    );
    for (id, e) in section.strains(result.q) {
        println!("Ряд {id}  {e:+.6} ‰");
    }
    let strip = section.strip_strength(load, false, 30.)?;
    println!("Полоса 30°, остаток {:.3e}", strip.residual);
    let q = [1., 1., 0., 0., 0., 0.];
    let base = OrientedSection::new(&shell, &rows[..4])?.resultants(q, Stage::Design);
    for a in [30., -30.] {
        rows[4].angle_deg = a;
        let f = OrientedSection::new(&shell, &rows)?.resultants(q, Stage::Design);
        let delta = |x: [f64; 3], y: [f64; 3]| -> [f64; 3] { std::array::from_fn(|j| x[j] - y[j]) };
        println!(
            "Вклад ряда при εx = εy = 1 ‰ и угле {a:+}°. ΔN = {:.4?} кН/м, ΔM = {:.4?} кН·м/м",
            delta(f.n, base.n),
            delta(f.m, base.m)
        );
    }
    Ok(())
}
