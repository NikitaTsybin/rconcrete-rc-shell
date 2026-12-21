use rconcrete_rc_shell::{Demand, Forces, Settings, Shell};

fn main() -> Result<(), String> {
    let slab = Shell::plate(
        200.,
        Settings {
            concrete: 3, // B30
            steel: 0,    // A500
            asbx: 35.,
            asby: 45.,
            astx: 35.,
            asty: 45.,
            ..Default::default()
        },
    );
    let forces = |mx| Forces {
        n: [0.; 3],
        m: [mx, 0., 0.],
    };
    let cases = [Demand {
        id: 1,
        design: forces(32.),
        design_long: forces(22.),
        normative: forces(26.),
        normative_long: forces(18.),
    }];
    let selected = slab.design(&cases)?;
    println!("As, cm²/m = {:?}", selected.areas);
    let check = slab.check(&cases, [8.04, 4.52, 5.65, 5.65])?;
    println!(
        "Pass: {}, ULS failure: {:?}",
        check.passed(),
        check.strength_failure
    );
    let cracks = check.cracks?;
    println!(
        "Short / long crack width, mm: {:.4} / {:.4}",
        cracks.crack_short, cracks.crack_long
    );
    Ok(())
}
