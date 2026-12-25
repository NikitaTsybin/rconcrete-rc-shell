use rconcrete_rc_shell::layered::*;
fn model() -> (Shell, RowLayout) {
    let sh = Shell::plate(
        1100.,
        Settings {
            concrete: 5,
            ..Default::default()
        },
    );
    let rows = std::array::from_fn(|i| {
        [0., 65.]
            .map(|dz| BarRow {
                cover_mm: 44. + 5. * i as f64 + dz,
                area_cm2: 35.,
                diameter_mm: Some(20.),
            })
            .to_vec()
    });
    (sh, rows)
}
fn flat(f: Load) -> State {
    std::array::from_fn(|i| if i < 3 { f.n[i] } else { f.m[i - 3] })
}
#[test]
fn derivative_sweep() {
    let (sh, rows) = model();
    let sec = Section::new(&sh, &rows).unwrap();
    let mut maxq = 0f64;
    let mut maxa = 0f64;
    let mut seed = 7100009u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.
    };
    for k in 0..405 {
        let stage = [
            Stage::Design,
            Stage::Sustained,
            Stage::Before,
            Stage::Cracked,
        ][k % 4];
        let q = match k {
            0 => [1.38773, 1.17214, 0.46361, 0.62441, -0.11999, 9.50202],
            1 => [-0.71, 0.35, 0., 0., 0., 0.],
            2 => [-0.155, 0.2, 0.23, 0.2, 0.2, 0.],
            3 => [-0.25, -0.25, 0., 0.13, 0.13, 0.],
            4 => [-0.31, 0.2, 0., 0.25, -0.31, 0.],
            _ => std::array::from_fn(|i| random() * if i < 3 { 2. } else { 5. }),
        };
        let jac = sec.derivatives(q, stage);
        for j in 0..6 {
            let h = 2e-6;
            let f = |delta: f64| {
                let mut b = q;
                b[j] += delta;
                flat(sec.resultants(b, stage))
            };
            let (a, b) = (f(-h), f(h));
            for i in 0..6 {
                let d = (b[i] - a[i]) / (2. * h);
                let x = jac.state[i][j];
                let err = (d - x).abs() / (1. + d.abs());
                maxq = maxq.max(err);
                assert!(
                    err < 0.00005,
                    "k={k} q={q:?} i={i} j={j} d={d} x={x} err={err}"
                );
            }
        }
        for j in 0..8 {
            let f = |delta: f64| {
                let mut a = rows.clone();
                a[j / 2][j % 2].area_cm2 += delta;
                flat(Section::new(&sh, &a).unwrap().resultants(q, stage))
            };
            let (a, b) = (f(-0.02), f(0.02));
            for i in 0..6 {
                let d = (b[i] - a[i]) / 0.04;
                let err = (d - jac.bars[j][i]).abs();
                maxa = maxa.max(err);
                assert!(err < 1e-8, "area {j} f{i} d={d} err={err}");
            }
        }
    }
    println!("state normalized {maxq:.3e}, area absolute {maxa:.3e}");
}
