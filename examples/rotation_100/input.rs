//! Данные регрессии по ПС1. Поворот тензоров независим от решателя.
//! Три напряжения в тс/м² и три момента в тс·м/м в порядке X, Y, XY.
use rconcrete_rc_shell::layered::oriented::{Face, GroupPlan, Layer};
use rconcrete_rc_shell::{Demand, Forces, Settings, Shell};
use serde::Deserialize;
use std::f64::consts::PI;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Case {
    pub id: u32,
    pub h_mm: f64,
    pub rows: usize,
    pub areas_0: [f64; 4],
    pub areas_45: [f64; 4],
    pub loads: Vec<(u64, [f64; 6], [f64; 6])>,
}

pub fn cases() -> Vec<Case> {
    serde_json::from_str(include_str!("../../tests/data/rotated_uls.json")).unwrap()
}

impl Case {
    pub fn demands(&self) -> Vec<Demand> {
        let h = self.h_mm;
        let force = |v: [f64; 6]| {
            let a = v.map(|x| x * 9.80665);
            Forces {
                n: [a[0], a[1], a[2]].map(|x| x * (h / 1000.)),
                m: [a[3], a[4], a[5]],
            }
        };
        self.loads
            .iter()
            .map(|&(id, u, l)| Demand {
                id,
                design: force(u),
                design_long: force(l),
                normative: Forces::default(),
                normative_long: Forces::default(),
            })
            .collect()
    }
}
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
pub fn shell(h: f64) -> Shell {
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
pub fn plan(h: f64, ang: f64) -> GroupPlan {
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
