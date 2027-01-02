use rconcrete_rc_shell::layered::{
    displacement,
    oriented::{Face, Layer, OrientedSection},
    Displacement, Stage, State,
};
use rconcrete_rc_shell::{Settings, Shell};
fn shell() -> Shell {
    Shell::plate(
        1100.,
        Settings {
            concrete: 5,
            steel: 0,
            asbx: 56.,
            astx: 72.,
            asby: 88.,
            asty: 44.,
            diameter_mm: 20.,
            ..Default::default()
        },
    )
}
fn layers(n: usize, a: f64) -> Vec<Layer> {
    (0..n)
        .map(|i| Layer {
            id: 1 + i as u32,
            face: if i % 2 == 0 {
                Face::MinusZ
            } else {
                Face::PlusZ
            },
            angle_deg: a,
            cover_mm: 55. + (i / 2) as f64 * 38.,
            area_cm2: 100. / n as f64,
            diameter_mm: 20.,
            group: None,
            max_area_cm2: None,
        })
        .collect()
}
fn force(s: &OrientedSection, q: State, stage: Stage) -> State {
    let f = s.resultants(q, stage);
    [f.n[0], f.n[1], f.n[2], f.m[0], f.m[1], f.m[2]]
}
#[test]
fn parallel_rows_preserve_transverse_concrete() {
    for n in [2, 4, 8, 12, 16] {
        let s = OrientedSection::new(&shell(), &layers(n, 0.)).unwrap();
        for axis in 0..2 {
            let mut q = [0.; 6];
            q[axis] = -0.2;
            displacement(Displacement::None);
            let base = force(&s, q, Stage::Design);
            for m in [
                Displacement::Full,
                Displacement::Axial,
                Displacement::Scalar,
                Displacement::Transverse,
            ] {
                displacement(m);
                let r = force(&s, q, Stage::Design);
                let expected = if axis == 0 || m == Displacement::Full {
                    72.
                } else {
                    0.
                };
                assert!((r[axis] - base[axis] - expected).abs() < 1e-8);
            }
        }
    }
}
#[test]
fn multi_angle_energy_and_derivatives() {
    let mut rows = layers(12, 0.);
    for (i, b) in rows.iter_mut().enumerate() {
        b.angle_deg = [0., 30., 45., 67., 90., 135.][i / 2];
    }
    let s = OrientedSection::new(&shell(), &rows).unwrap();
    for m in [Displacement::Scalar, Displacement::Transverse] {
        displacement(m);
        for stage in [
            Stage::Design,
            Stage::Sustained,
            Stage::Before,
            Stage::Cracked,
        ] {
            for q in [
                [-0.8, 0.5, 0.94, 0.1, -0.05, 0.1],
                [-0.2, -0.18, 0.07, 0.05, 0.03, 0.02],
                [0.02, -0.1, 0.22, 0.004, -0.003, -0.01],
            ] {
                let j = s.derivatives(q, stage);
                let scale = [1., 1., 1., -2. / 1.1, -2. / 1.1, -2. / 1.1];
                let h = 1e-6;
                for k in 0..6 {
                    let mut lo = q;
                    let mut hi = q;
                    lo[k] -= h;
                    hi[k] += h;
                    let f = force(&s, hi, stage);
                    let g = force(&s, lo, stage);
                    for i in 0..6 {
                        let d = (f[i] - g[i]) / (2. * h);
                        assert!(
                            (j.state[i][k] - d).abs() < 0.0001 + 1e-6 * d.abs(),
                            "{m:?} {stage:?} {q:?} {i} {k} {} {d}",
                            j.state[i][k]
                        );
                        assert!((j.state[i][k] * scale[i] - j.state[k][i] * scale[k]).abs() < 1e-8);
                    }
                }
                for k in 0..rows.len() {
                    let mut a = rows.clone();
                    a[k].area_cm2 += 0.1;
                    let f = force(&OrientedSection::new(&shell(), &a).unwrap(), q, stage);
                    let g = force(&s, q, stage);
                    for i in 0..6 {
                        assert!((10. * (f[i] - g[i]) - j.bars[k][i]).abs() < 1e-7);
                    }
                }
            }
        }
    }
}

// 100 cm2/m total, 12 rows, uniform strain. Compare the concrete correction
// with an independent sum of uniaxial laws for opposing inclinations.
#[test]
fn diagonal_compression_and_pure_shear() {
    let mut rows = layers(12, 0.);
    let fc = |e: f64| -> f64 {
        let u = (-e).max(0.);
        if u <= 13.2 / 36. {
            -36. * u
        } else {
            -(13.2 + 8.8 * ((u - 13.2 / 36.) / (2. - 13.2 / 36.)).min(1.))
        }
    };
    for skew in [false, true] {
        if skew {
            for (i, row) in rows.iter_mut().enumerate() {
                row.angle_deg = [0., 30., 45., 90., 135., 150.][i / 2];
            }
        }
        let s = OrientedSection::new(&shell(), &rows).unwrap();
        for q in [
            [0., 0., 2., 0., 0., 0.],
            [0.4, -1., 0., 0., 0., 0.],
            [0., -1., 0., 0., 0., 0.],
            [-1., -1., 0., 0., 0., 0.],
        ] {
            displacement(Displacement::None);
            let base = force(&s, q, Stage::Design);
            displacement(Displacement::Scalar);
            let res = force(&s, q, Stage::Design);
            let mut expected = base;
            for row in &rows {
                let (b, a) = row.angle_deg.to_radians().sin_cos();
                let p = [a * a, b * b, a * b];
                let e = q[0] * p[0] + q[1] * p[1] + q[2] * p[2];
                for i in 0..3 {
                    expected[i] -= 0.1 * row.area_cm2 * fc(e) * p[i];
                }
            }
            for i in 0..6 {
                assert!(
                    (expected[i] - res[i]).abs() < 1e-8,
                    "{q:?} {skew} {i} {} {}",
                    expected[i],
                    res[i]
                );
            }
            if q[2] > 0. && !skew {
                displacement(Displacement::Transverse);
                let other = force(&s, q, Stage::Design);
                assert!((res[2] - base[2]).abs() < 1e-9);
                assert!((other[2] - base[2] - 5. * fc(-1.)).abs() < 1e-8);
            }
        }
    }
}
