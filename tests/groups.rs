use rconcrete_rc_shell::{
    layered::{
        oriented::{GroupPlan, Layer, OrientedSection},
        Stage,
    },
    ConcreteFactors, Demand, Forces, Settings, Shell,
};
fn rows() -> Vec<Layer> {
    serde_json::from_str(include_str!("../examples/grouped_wall.json")).unwrap()
}
fn settings() -> Settings {
    Settings {
        concrete: 5,
        steel: 0,
        wall_height_mm: Some(3600.),
        wall_length_factor: 0.4,
        concrete_factors: ConcreteFactors {
            gamma_b3: 0.85,
            ..Default::default()
        },
        ..Default::default()
    }
}
fn loads() -> [Demand; 1] {
    [Demand {
        id: 1,
        design: Forces {
            n: [35., -500., 25.],
            m: [85., 165., 8.],
        },
        design_long: Forces {
            n: [12., -300., 20.],
            m: [67., 138., 6.],
        },
        normative: Forces::default(),
        normative_long: Forces::default(),
    }]
}
fn plate() -> Shell {
    Shell::plate(300., settings())
}
#[test]
fn wall_pairs_change_together() {
    let wall = Shell::wall(300., settings(), 3.6, 1.44);
    let p = GroupPlan::new(&wall, &rows()).unwrap();
    let d = p.design_strength(&loads()).unwrap();
    let (x, y) = (d.areas[&1], d.areas[&2]);
    assert!(x > 3. && y > 3. && (x - y).abs() > 0.1);
    assert_eq!(
        d.layers.iter().map(|r| r.area_cm2).collect::<Vec<_>>(),
        [x, y, y, x]
    );
    assert!((d.total_cm2 - 2. * (x + y)).abs() < 1e-10);
    p.check_strength(&loads(), &[x, y]).unwrap();
    for a in [[x - 0.01, y], [x, y - 0.01]] {
        assert!(p.check_strength(&loads(), &a).is_err());
    }
}
#[test]
fn three_oblique_and_axial_share_one_unknown() {
    let mut r = rows();
    let mut extra = r[0];
    extra.angle_deg = 30.;
    extra.id = 5;
    extra.cover_mm = 90.;
    extra.group = Some(1);
    r.push(extra);
    r[2].group = None;
    r[2].area_cm2 = 9.;
    let p = GroupPlan::new(&plate(), &r).unwrap();
    assert_eq!(p.groups()[0].layer_ids, [1, 4, 5]);
    let a = p.layout(&[10., 11.]).unwrap();
    assert_eq!(
        a.iter().map(|r| r.area_cm2).collect::<Vec<_>>(),
        [10., 11., 9., 10., 10.]
    );
    let q = [0.6, -0.5, 0.12, 0.1, -0.13, 0.02];
    let g = p.derivatives(&[10., 11.], q, Stage::Design).unwrap();
    for j in 0..2 {
        let f = |v| {
            let mut x = [10., 11.];
            x[j] += v;
            let load = OrientedSection::new(&plate(), &p.layout(&x).unwrap())
                .unwrap()
                .resultants(q, Stage::Design);
            [
                load.n[0], load.n[1], load.n[2], load.m[0], load.m[1], load.m[2],
            ]
        };
        let (l, h) = (f(-1e-4), f(1e-4));
        for k in 0..6 {
            assert!((g[j][k] - (h[k] - l[k]) / 2e-4).abs() < 1e-6);
        }
    }
    let mut d = loads();
    d[0].design = Forces {
        n: [430., 100., 10.],
        m: [0.; 3],
    };
    d[0].design_long = Forces::default();
    let result = p.design_strength(&d).unwrap();
    let x = result.areas[&1];
    let y = result.areas[&2];
    assert!(x > 3.);
    assert_eq!(
        result.layers.iter().map(|r| r.area_cm2).collect::<Vec<_>>(),
        [x, y, 9., x, x]
    );
    assert!((result.total_cm2 - (3. * x + y + 9.)).abs() < 1e-10);
}
#[test]
fn bounds_fixed_and_nonconsecutive_ids() {
    let mut r = rows();
    r[0].group = Some(99);
    r[3].group = Some(99);
    r[3].area_cm2 = 7.;
    r[0].max_area_cm2 = Some(8.);
    let p = GroupPlan::new(&plate(), &r).unwrap();
    assert_eq!(p.groups()[1].id, 99);
    assert_eq!(p.groups()[1].min_cm2, 7.);
    assert_eq!(p.groups()[1].max_cm2, 8.);
    assert!(p.layout(&[3., 7.]).is_ok());
    for v in [6., 9., f64::NAN] {
        assert!(p.layout(&[3., v]).is_err());
    }
    r[3].area_cm2 = 9.;
    assert!(GroupPlan::new(&plate(), &r).is_err());
}
#[test]
fn arbitrary_number_of_rows_and_groups() {
    let mut r = vec![];
    for id in 1..=35 {
        let mut a = rows()[0];
        a.id = id;
        a.angle_deg = (id * 5) as f64;
        a.group = Some(if id <= 24 { 100 } else { id });
        r.push(a);
    }
    let p = GroupPlan::new(&plate(), &r).unwrap();
    assert_eq!(p.groups().len(), 12);
    let d = p
        .design_strength(&[Demand {
            id: 1,
            design: Forces::default(),
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        }])
        .unwrap();
    assert_eq!(d.layers.len(), 35);
    assert_eq!(d.total_cm2, 105.);
    assert_eq!(p.groups().last().unwrap().layer_ids.len(), 24);
}
#[test]
fn direction_cap_counts_every_member() {
    let mut r = rows();
    let mut b = r[1];
    b.id = 8;
    b.cover_mm = 88.;
    b.angle_deg = -90.;
    r.push(b);
    let p = GroupPlan::new(&plate(), &r).unwrap();
    assert_eq!(p.groups()[1].max_cm2, 75.);
    assert!(p.layout(&[5., 75.01]).is_err());
    assert!(p.layout(&[5., 75.]).is_ok());
}
#[test]
fn old_json_rows_stay_fixed() {
    let r: Vec<Layer> =
        serde_json::from_str(include_str!("../examples/angle_layers.json")).unwrap();
    let p = GroupPlan::new(&plate(), &r).unwrap();
    assert_eq!(p.groups().len(), 0);
    let mut d = loads();
    d[0].design = Forces::default();
    d[0].design_long = Forces::default();
    assert_eq!(p.design_strength(&d).unwrap().total_cm2, 48.);
    d[0].design_long.n[1] = 10000.;
    assert!(p.design_strength(&d).is_err());
}
