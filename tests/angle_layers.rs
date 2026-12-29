use rconcrete_rc_shell::layered::{
    oriented::{Layer, OrientedSection},
    Load, Settings, Shell, Stage, State,
};
fn data() -> Vec<Layer> {
    serde_json::from_str(include_str!("../examples/angle_layers.json")).unwrap()
}
fn sec(r: &[Layer]) -> OrientedSection {
    OrientedSection::new(
        &Shell::plate(
            300.,
            Settings {
                concrete: 5,
                steel: 0,
                ..Default::default()
            },
        ),
        r,
    )
    .unwrap()
}
fn near(x: f64, y: f64) {
    assert!(
        (x - y).abs() < 2e-6 * (1. + x.abs().max(y.abs())),
        "{x} vs {y}"
    );
}
fn flat(f: Load) -> State {
    [f.n[0], f.n[1], f.n[2], f.m[0], f.m[1], f.m[2]]
}
#[test]
fn separate_rows_and_projections() {
    let r = data();
    let s = sec(&r);
    for (p, z) in s
        .project(0.)
        .unwrap()
        .iter()
        .zip([-100., -80., 100., 80., -60.])
    {
        near(p.z_mm, z);
    }
    for (a, x) in [(0., 6.), (90., 2.), (30., 8.), (120., 0.), (-150., 8.)] {
        near(s.project(a).unwrap()[4].area_cm2, x);
    }
    assert!(s
        .strip_strength(
            Load {
                n: [-400., -300., 50.],
                m: [18., -10., 3.]
            },
            false,
            30.
        )
        .is_ok());
}
#[test]
fn shear_and_moment_signs() {
    let mut r = data();
    let q = [1., 1., 0., 0., 0., 0.];
    let base = flat(sec(&r[..4]).resultants(q, Stage::Design));
    for a in [30., -30., 210., 150.] {
        r[4].angle_deg = a;
        let s = sec(&r);
        let sc = 0.5 * (2. * a.to_radians()).sin();
        near(s.strains([0., 0., 1., 0., 0., 0.])[4].1, sc);
        let f = flat(s.resultants(q, Stage::Design));
        for (j, v) in [120., 40., 160. * sc].into_iter().enumerate() {
            near(f[j] - base[j], v);
            near(f[j + 3] - base[j + 3], 0.06 * v);
        }
    }
}
#[test]
fn derivatives_for_every_layer_and_state() {
    let rows = data();
    let s = sec(&rows);
    let h = 1e-5;
    for q in [
        [-0.8, -0.4, 0.2, 0.2, 0.15, -0.1],
        [0.65, -0.7, 0.33, 0.09, -0.11, 0.13],
        [2.6, 3., 0.2, 0.1, 0., 0.],
    ] {
        let d = s.derivatives(q, Stage::Design);
        for k in 0..6 {
            let f = |v| {
                let mut p = q;
                p[k] += v;
                flat(s.resultants(p, Stage::Design))
            };
            let (a, b) = (f(h), f(-h));
            for i in 0..6 {
                near(d.state[i][k], (a[i] - b[i]) / (2. * h));
            }
        }
        for k in 0..rows.len() {
            let f = |v| {
                let mut p = rows.clone();
                p[k].area_cm2 += v;
                flat(sec(&p).resultants(q, Stage::Design))
            };
            let (a, b) = (f(h), f(-h));
            for i in 0..6 {
                near(d.bars[k][i], (a[i] - b[i]) / (2. * h));
            }
        }
    }
}
#[test]
fn rotation_of_whole_section() {
    let rows = data();
    let q = [-0.73, 0.51, 0.32, 0.91, -0.62, 0.35];
    for stage in [Stage::Design, Stage::Sustained] {
        let f = flat(sec(&rows).resultants(q, stage));
        for deg in 0..180 {
            let mut r = rows.clone();
            for layer in &mut r {
                layer.angle_deg += deg as f64;
            }
            let (s, c) = (deg as f64).to_radians().sin_cos();
            let rotate = |mut v: State, k: f64| {
                for i in [0, 3] {
                    let (x, y, t) = (v[i], v[i + 1], v[i + 2] / k);
                    v[i] = x * c * c + y * s * s - 2. * c * s * t;
                    v[i + 1] = x * s * s + y * c * c + 2. * c * s * t;
                    v[i + 2] = k * ((x - y) * c * s + (c * c - s * s) * t);
                }
                v
            };
            let new = sec(&r);
            let rotated = rotate(q, 2.);
            let g = flat(new.resultants(rotated, stage));
            for (x, y) in g.into_iter().zip(rotate(f, 1.)) {
                near(x, y);
            }
            for (a, b) in sec(&rows).strains(q).iter().zip(new.strains(rotated)) {
                near(a.1, b.1);
            }
        }
    }
}
#[test]
fn solve_with_only_oblique_rows() {
    let mut rows = data();
    let mut extra = rows[4];
    extra.id = 6;
    extra.face = rows[2].face;
    rows.push(extra);
    for (r, a) in rows.iter_mut().zip([23., 113., 113., 23., 53., 53.]) {
        r.angle_deg = a;
    }
    let s = sec(&rows);
    for (stage, long) in [(Stage::Design, false), (Stage::Sustained, true)] {
        for q in [
            [-0.35, -0.23, 0.1, 0.19, -0.1, 0.05],
            [0.5, 0.35, 0.2, 0.1, -0.13, 0.01],
        ] {
            let f = s.resultants(q, stage);
            let v = s.strength(f, long).unwrap();
            assert!(v.passed());
            for (a, b) in flat(s.resultants(v.q, stage)).iter().zip(flat(f)) {
                near(*a, b);
            }
        }
    }
}
#[test]
fn reject_invalid_allow_coincident() {
    let mut r = data();
    let shell = Shell::plate(300., Settings::default());
    r[1].cover_mm = r[0].cover_mm;
    assert!(OrientedSection::new(&shell, &r).is_ok());
    r[1].id = r[0].id;
    assert!(OrientedSection::new(&shell, &r).is_err());
    r[1].id = 2;
    r[1].angle_deg = f64::NAN;
    assert!(OrientedSection::new(&shell, &r).is_err());
}
