//! Поворот тензоров и всех рядов выполняем независимо от кода решателя.
//! В сокращённых данных есть только h и пары расчётных усилий ПС1.
//! Три напряжения в тс/м² и три момента в тс·м/м в порядке X, Y, XY.
use rconcrete_rc_shell::{Demand, Forces, Settings, Shell};
use std::collections::BTreeMap;
type Data = BTreeMap<String, (f64, Vec<(u64, [f64; 6], [f64; 6])>)>;
fn sample(id: u32) -> (f64, Vec<Demand>) {
    let mut cases: Data = serde_json::from_str(include_str!("data/rotated_uls.json")).unwrap();
    let (h, pairs) = cases.remove(&id.to_string()).unwrap();
    let force = |v: [f64; 6]| {
        let a = v.map(|x| x * 9.80665);
        Forces {
            n: [a[0], a[1], a[2]].map(|x| x * (h / 1000.)),
            m: [a[3], a[4], a[5]],
        }
    };
    (
        h,
        pairs
            .into_iter()
            .map(|(id, u, l)| Demand {
                id,
                design: force(u),
                design_long: force(l),
                normative: Forces::default(),
                normative_long: Forces::default(),
            })
            .collect(),
    )
}
use rconcrete_rc_shell::layered::oriented::{Face, GroupPlan, Layer};
use std::f64::consts::PI;
fn bg(h: f64) -> f64 {
    if h > 1000. {
        20.
    } else {
        16.
    }
}
fn area(d: f64, step: f64) -> f64 {
    PI * d * d / 4. * 10. / step
}
fn shell(h: f64) -> Shell {
    Shell::plate(
        h,
        Settings {
            concrete: 5,
            steel: 0,
            asbx: 56.,
            astx: 72.,
            asby: 88.,
            asty: 44.,
            diameter_mm: 32.,
            minimum_percent: (area(bg(h), 250.) * 100.).floor() / (10. * h),
            maximum_percent: Some(10.),
            acrcl: 0.3,
            acrcsh: 0.4,
            ..Default::default()
        },
    )
}
fn plan(h: f64, ang: f64) -> GroupPlan {
    let rows: Vec<_> = (0..4)
        .map(|j| Layer {
            id: j as u32 + 1,
            group: Some(j as u32 + 1),
            max_area_cm2: None,
            face: if j % 2 == 0 {
                Face::MinusZ
            } else {
                Face::PlusZ
            },
            angle_deg: ang + if j < 2 { 0. } else { 90. },
            cover_mm: [56., 72., 88., 44.][j],
            diameter_mm: bg(h),
            area_cm2: area(bg(h), 250.),
        })
        .collect();
    let mut p = GroupPlan::new(&shell(h), &rows).unwrap();
    for (r, cover) in rows.iter().zip([122., 128., 158., 100.]) {
        let dia = if r.face == Face::MinusZ { 32. } else { 28. };
        p = p
            .with_second_row(r.id, r.area_cm2 + area(dia, 125.), r.id + 4, cover, dia)
            .unwrap();
    }
    p
}
use rconcrete_rc_shell::layered::{oriented::OrientedSection, Stage};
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
    let (h, orig) = sample(id);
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
            let bad = [121.31; 4];
            let load = d.iter().find(|f| f.id == 68960).unwrap().design;
            let sec = OrientedSection::new(&shell(h), &p.layout(&bad).unwrap()).unwrap();
            let sol = sec.strength(load, false).unwrap();
            assert!(sol.compression_exceeded && !sol.passed());
            assert!(p.check_strength(&d, &bad).is_err());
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
