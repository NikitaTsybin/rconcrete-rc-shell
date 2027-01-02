#[path = "../examples/rotation_100/input.rs"]
mod input;
use input::{cases, plan, shell};
use rconcrete_rc_shell::layered::{oriented::OrientedSection, Stage};

#[test]
fn rotation_dataset_is_complete() {
    let c = cases();
    assert_eq!(c.len(), 100);
    assert!(c.windows(2).all(|p| p[0].id < p[1].id));
    assert_eq!(c.iter().map(|x| x.loads.len()).sum::<usize>(), 1297);
    for case in c {
        assert!(!case.loads.is_empty());
        for (angle, a) in [(0., case.areas_0), (45., case.areas_45)] {
            let layout = plan(case.h_mm, angle).layout(&a).unwrap();
            assert_eq!(layout.len(), case.rows);
        }
    }
}

fn turn_tensor(f: [f64; 3], theta: f64) -> [f64; 3] {
    let (s, c) = theta.to_radians().sin_cos();
    let [x, y, t] = f;
    [
        c * c * x + s * s * y - 2. * c * s * t,
        s * s * x + c * c * y + 2. * c * s * t,
        c * s * (x - y) + (c * c - s * s) * t,
    ]
}
fn check(id: u32, angles: &[f64]) {
    let case = cases().into_iter().find(|c| c.id == id).unwrap();
    let (h, orig) = (case.h_mm, case.demands());
    let mut base: Option<Vec<f64>> = None;
    for &theta in angles {
        let mut d = orig.clone();
        for c in &mut d {
            for t in [
                &mut c.design,
                &mut c.design_long,
                &mut c.normative,
                &mut c.normative_long,
            ] {
                t.n = turn_tensor(t.n, theta);
                t.m = turn_tensor(t.m, theta)
            }
        }
        let p = plan(h, theta);
        if id == 12589 || id == 13381 {
            let (num, a) = if id == 12589 {
                (
                    107757,
                    [
                        19.36283079801943,
                        66.93805208364122,
                        66.93805208364122,
                        66.93805208364122,
                    ],
                )
            } else {
                (
                    119506,
                    [
                        12.566370614359174,
                        38.15215028395856,
                        39.73147273041607,
                        33.66258302444061,
                    ],
                )
            };
            let load = d.iter().find(|f| f.id == num).unwrap().design;
            let sec = OrientedSection::new(&shell(h), &p.layout(&a).unwrap()).unwrap();
            let q = sec.strength(load, false).unwrap();
            assert!(q.passed());
            let f = sec.resultants(q.q, Stage::Design);
            let delta = |a: [f64; 3], b: [f64; 3]| {
                a.into_iter()
                    .zip(b)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0., f64::max)
            };
            let nr = delta(load.n, f.n);
            let mr = delta(load.m, f.m);

            assert!(
                nr < 1e-6 && mr < 1e-6,
                "КЭ {id}, {num}, {theta}°, dN={nr:e}, dM={mr:e}"
            );
        }
        if id == 9917 {
            assert!(p.check_strength(&d, &[12.566370614359174; 4]).is_err());
            let uniform = [121.31; 4];
            let load = d.iter().find(|f| f.id == 68960).unwrap().design;
            let sec = OrientedSection::new(&shell(h), &p.layout(&uniform).unwrap()).unwrap();
            use rconcrete_rc_shell::layered::{displacement, Displacement};
            displacement(Displacement::Full);
            let sol = sec.strength(load, false).unwrap();
            assert!(sol.compression_exceeded && !sol.passed());
            assert!(p.check_strength(&d, &uniform).is_err());
            displacement(Displacement::Scalar);
            let sol = sec.strength(load, false).unwrap();
            assert!(sol.passed());
            p.check_strength(&d, &uniform).unwrap();
        }
        let answer = p.design_strength(&d).unwrap();
        let a = answer.areas.values().copied().collect::<Vec<_>>();
        let expected = base.get_or_insert_with(|| a.clone());
        let max = a
            .iter()
            .zip(expected.iter())
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max);
        p.check_strength(&d, expected).unwrap();
        plan(h, 0.).check_strength(&orig, &a).unwrap();
        assert_eq!(a.len(), 4);
        assert!(max < 1e-6, "КЭ {id}, {theta}°, ΔA={max:e}, {a:?}");
    }
}

#[test]
fn equilibrium_in_both_frames() {
    for id in [12589, 13381] {
        check(id, &[0., 45., 17., 90., 135.]);
    }
}
#[test]
fn unequal_growth_after_symmetric_start_fails() {
    check(9917, &[0., 45., 17., 90., 135.]);
}
#[test]
fn cross_check_close_to_limits() {
    for id in [6106, 14938, 12825, 12235] {
        check(id, &[0., 45.]);
    }
}
#[test]
fn derivative_follows_active_row_after_split() {
    let p = plan(1100., 45.);
    let x = [90., 16., 97., 105.];
    let q = [-0.09, 0.07, 0.02, 0.15, -0.05, 0.08];
    let response = |a: &[f64]| {
        let r = p.layout(a).unwrap();
        assert_eq!(r.len(), 7);
        let section = OrientedSection::new(&shell(1100.), &r).unwrap();
        section.derivatives(q, Stage::Design).bars
    };
    let bars = response(&x);
    let grads = p.derivatives(&x, q, Stage::Design).unwrap();
    for (j, i) in [4, 1, 5, 6].into_iter().enumerate() {
        assert_eq!(grads[j], bars[i]);
    }
    assert!(p.with_second_row(1, 90., 9, 150., 28.).is_err());
}
