//! Independent model-verification fixtures (generated outside the Rust solver).
use rconcrete_rc_shell::{
    ndm::Section, BarRow, Demand, DesignMethod, Forces, RowLayout, Settings, Shell, WoodRule,
};
use serde_json::Value;

fn data() -> Value {
    let d: Value = serde_json::from_str(include_str!("data/independent_reference.json")).unwrap();
    for (field, count) in [("ndm", 210), ("uls", 12), ("sls", 8), ("wall", 6)] {
        let cases = d[field].as_array().unwrap();
        assert_eq!(cases.len(), count);
        assert_eq!(
            cases
                .iter()
                .map(id)
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            count
        );
    }
    assert_eq!(
        d["ndm"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|v| v["inverse"] == true)
            .count(),
        168
    );
    d
}
fn n(v: &Value) -> f64 {
    v.as_f64().unwrap()
}
fn id(v: &Value) -> &str {
    v["id"].as_str().unwrap()
}
fn array<const N: usize>(v: &Value) -> [f64; N] {
    assert_eq!(v.as_array().unwrap().len(), N);
    std::array::from_fn(|i| n(&v[i]))
}
fn force(v: &Value) -> Forces {
    Forces {
        n: array(&v[0]),
        m: array(&v[1]),
    }
}
fn rows(v: &Value) -> RowLayout {
    std::array::from_fn(|i| {
        v[i].as_array()
            .unwrap()
            .iter()
            .map(|r| BarRow {
                cover_mm: n(&r[0]),
                area_cm2: n(&r[1]),
                diameter_mm: Some(n(&r[2])),
            })
            .collect()
    })
}
fn settings() -> Settings {
    Settings {
        concrete: 2,
        steel: 0,
        ..Settings::default()
    }
}
fn demand(
    design: Forces,
    design_long: Forces,
    normative: Forces,
    normative_long: Forces,
) -> Demand {
    Demand {
        id: 1,
        design,
        design_long,
        normative,
        normative_long,
    }
}
fn close(case: &str, field: &str, actual: f64, expected: f64, abs: f64, rel: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= abs + rel * expected.abs(),
        "{case}: {field}: actual {actual:.12e}, expected {expected:.12e}, tolerance {:.3e}",
        abs + rel * expected.abs()
    );
}
fn section(v: &Value) -> Section {
    Section {
        h: n(&v["h"]),
        ab: n(&v["ab"]),
        at: n(&v["at"]),
        rb: n(&v["rb"]),
        eb: n(&v["eb"]),
        rt: n(&v["rt"]),
        rs: n(&v["rs"]),
        rsc: n(&v["rsc"]),
    }
}

#[test]
fn independent_forward_ndm() {
    let d = data();
    for v in d["ndm"].as_array().unwrap() {
        let s = section(v);
        let a = array(&v["areas"]);
        let got = s.nm(n(&v["e"]), n(&v["k"]), a, v["tension"].as_bool().unwrap());
        close(id(v), "N [N]", got[0], n(&v["n"]), 1e-5, 1e-9);
        close(id(v), "M [N mm]", got[1], n(&v["m"]), 1e-3, 1e-9);
    }
}
#[test]
fn independent_inverse_ndm() {
    let d = data();
    for v in d["ndm"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|v| v["inverse"].as_bool().unwrap())
    {
        let s = section(v);
        let a = array(&v["areas"]);
        let tension = v["tension"].as_bool().unwrap();
        let load = [n(&v["n"]) / 1000., n(&v["m"]) / 1e6];
        let st = s.equilibrium(load, a, tension, None).unwrap_or_else(|| {
            panic!(
                "{}: equilibrium not found for known admissible state",
                id(v)
            )
        });
        assert!(
            st.e.is_finite() && st.k.is_finite() && st.residual.is_finite() && st.residual < 1e-8,
            "{}: {st:?}",
            id(v)
        );
        // Independent admissibility check (not Section::bounds).
        let lo = st.e - st.k.abs() * s.h / 2.;
        let hi = st.e + st.k.abs() * s.h / 2.;
        let limit = if hi >= 0. {
            0.0035
        } else {
            0.0035 - 0.0015 * hi / lo
        };
        assert!(lo >= -limit - 1e-10, "{}: concrete strain", id(v));
        for z in [s.ab - s.h / 2., s.h / 2. - s.at] {
            assert!(
                (st.e + st.k * z).abs() <= 0.025 + 1e-10,
                "{}: steel strain",
                id(v)
            );
        }
        if tension && hi > 0. {
            assert!(
                hi <= 0.00015 - 0.00005 * lo.max(0.) / hi + 1e-10,
                "{}: cracking strain",
                id(v)
            );
        }
        let got = s.nm(st.e, st.k, a, tension);
        close(id(v), "inverse N [N]", got[0], n(&v["n"]), 0.01, 1e-8);
        close(id(v), "inverse M [N mm]", got[1], n(&v["m"]), 2., 1e-8);
    }
}
#[test]
fn a500_compression_plateau_two_explicit_material_models() {
    let d = data();
    let a = d["ndm"].as_array().unwrap();
    let short = section(a.iter().find(|x| id(x) == "Rsc_400").unwrap());
    let long = section(a.iter().find(|x| id(x) == "Rsc_435").unwrap());
    for e in [-0.001, -0.002] {
        close(
            "A500",
            "same elastic stress",
            short.steel(e),
            long.steel(e),
            1e-10,
            0.,
        );
    }
    close("A500", "Rsc400", short.steel(-0.0025), -400., 1e-10, 0.);
    close("A500", "Rsc435", long.steel(-0.0025), -435., 1e-10, 0.);
    // This verifies the section law for explicitly supplied Rsc, not selection by load duration.
}
#[test]
fn fixed_layout_uls_witnesses_and_axial_bounds() {
    let d = data();
    let z = Forces::default();
    for v in d["uls"].as_array().unwrap() {
        let shell = Shell::plate(n(&v["h"]), settings());
        let r = rows(&v["rows"]);
        let report = shell
            .check_rows(&[demand(force(&v["design"]), z, z, z)], &r)
            .unwrap_or_else(|e| panic!("{}: {e}", id(v)));
        let expected = v["expected"].as_bool().unwrap();
        assert_eq!(report.passed(), expected, "{}: {report:?}", id(v));
        assert_eq!(
            report.strength_failure.is_none(),
            expected,
            "{}: ULS",
            id(v)
        );
        for (i, group) in r.iter().enumerate() {
            close(
                id(v),
                "fixed area",
                report.areas[i],
                group.iter().map(|b| b.area_cm2).sum(),
                1e-10,
                0.,
            );
        }
    }
}
#[test]
fn fixed_layout_sls_independent_widths() {
    let d = data();
    let z = Forces::default();
    for v in d["sls"].as_array().unwrap() {
        let shell = Shell::plate(n(&v["h"]), settings());
        let r = rows(&v["rows"]);
        let report = shell
            .check_rows(&[demand(z, z, force(&v["full"]), force(&v["long"]))], &r)
            .unwrap_or_else(|e| panic!("{}: {e}", id(v)));
        let cr = report.cracks.unwrap_or_else(|e| panic!("{}: {e}", id(v)));
        // Width tolerances include angular discretization/refinement differences.
        close(
            id(v),
            "short crack [mm]",
            cr.crack_short,
            n(&v["width_short"]),
            2e-5,
            0.005,
        );
        close(
            id(v),
            "long crack [mm]",
            cr.crack_long,
            n(&v["width_long"]),
            2e-5,
            0.005,
        );
        close(
            id(v),
            "cracking load ratio",
            cr.crack_ratio,
            n(&v["ratio"]),
            2e-4,
            0.005,
        );
        close(
            id(v),
            "utilization",
            cr.utilization,
            (n(&v["width_short"]) / 0.4).max(n(&v["width_long"]) / 0.3),
            1e-4,
            0.005,
        );
    }
}
#[test]
fn multilayer_wall_rigidity_and_moment_amplification() {
    let d = data();
    let z = Forces::default();
    for v in d["wall"].as_array().unwrap() {
        let mut shell = Shell::wall(n(&v["h"]), settings(), n(&v["height"]), n(&v["effective"]));
        let r = rows(&v["rows"]);
        let loads = [demand(force(&v["design"]), force(&v["design_long"]), z, z)];
        let result = shell.check_rows(&loads, &r);
        if v["expected_error"].as_bool() == Some(true) {
            assert!(
                result.unwrap_err().contains("Ncr"),
                "{}: instability must be rejected",
                id(v)
            );
            continue;
        }
        let report = result.unwrap_or_else(|e| panic!("{}: {e}", id(v)));
        let refs = v["effects"].as_array().unwrap();
        assert_eq!(report.wall_effects.len(), refs.len(), "{}", id(v));
        for x in refs {
            let e = report
                .wall_effects
                .iter()
                .find(|e| {
                    e.long_term == x["long_term"].as_bool().unwrap()
                        && e.reverse == x["reverse"].as_bool().unwrap()
                })
                .unwrap();
            for (field, got) in [
                ("compression_kn_m", e.compression_kn_m),
                ("m0_kn_m_per_m", e.m0_kn_m_per_m),
                ("d_kn_m2", e.d_kn_m2),
                ("ncr_kn_m", e.ncr_kn_m),
                ("eta", e.eta),
                ("my_kn_m_per_m", e.my_kn_m_per_m),
            ] {
                close(id(v), field, got, n(&x[field]), 1e-8, 1e-9);
            }
        }
        shell.second_order = true;
        assert!(
            shell
                .check_rows(&loads, &r)
                .unwrap()
                .wall_effects
                .is_empty(),
            "{}: duplicated amplification",
            id(v)
        );
    }
}
fn rotate90(f: Forces) -> Forces {
    Forces {
        n: [f.n[1], f.n[0], -f.n[2]],
        m: [f.m[1], f.m[0], -f.m[2]],
    }
}
fn reflect(f: Forces) -> Forces {
    Forces {
        n: f.n,
        m: f.m.map(|x| -x),
    }
}
#[test]
fn rotation_and_thickness_reflection_invariants() {
    let d = data();
    let v = &d["sls"][4];
    let r = rows(&v["rows"]);
    let shell = Shell::plate(n(&v["h"]), settings());
    let z = Forces::default();
    let full = force(&v["full"]);
    let long = force(&v["long"]);
    let u = Forces {
        n: [80., -150., 30.],
        m: [25., -20., 12.],
    };
    let base = shell.check_rows(&[demand(u, z, full, long)], &r).unwrap();
    let rotated = [r[2].clone(), r[3].clone(), r[0].clone(), r[1].clone()];
    let mirrored = [r[1].clone(), r[0].clone(), r[3].clone(), r[2].clone()];
    let q1 = shell
        .check_rows(
            &[demand(rotate90(u), z, rotate90(full), rotate90(long))],
            &rotated,
        )
        .unwrap();
    let q2 = shell
        .check_rows(
            &[demand(reflect(u), z, reflect(full), reflect(long))],
            &mirrored,
        )
        .unwrap();
    assert_eq!(
        base.strength_failure.is_none(),
        q1.strength_failure.is_none()
    );
    assert_eq!(
        base.strength_failure.is_none(),
        q2.strength_failure.is_none()
    );
    let b = base.cracks.unwrap();
    for (name, q) in [("rotation", q1), ("reflection", q2)] {
        let c = q.cracks.unwrap();
        close(name, "short", c.crack_short, b.crack_short, 2e-5, 0.005);
        close(name, "long", c.crack_long, b.crack_long, 2e-5, 0.005);
    }
}
#[test]
fn multilayer_sizing_respects_caps_and_strength_floor() {
    let shell = Shell::plate(
        300.,
        Settings {
            maximum_percent: Some(2.),
            ..settings()
        },
    );
    let caps: RowLayout = std::array::from_fn(|i| {
        vec![
            BarRow {
                cover_mm: 25. + 5. * i as f64,
                area_cm2: 5.,
                diameter_mm: Some(12.),
            },
            BarRow {
                cover_mm: 60. + 5. * i as f64,
                area_cm2: 30.,
                diameter_mm: Some(16.),
            },
        ]
    });
    let u = Forces {
        n: [30., -70., 25.],
        m: [55., -19., 12.],
    };
    let z = Forces::default();
    let sls = Forces {
        n: [20., -45., 15.],
        m: [65., -15., 8.],
    };
    let loads = [demand(u, z, sls, sls)];
    let q = shell
        .design_rows_with_method(&loads, &caps, [None; 4], DesignMethod::Combined)
        .unwrap();
    assert!(q.verification.passed());
    assert!(shell.check_rows(&loads, &q.rows).unwrap().passed());
    assert!(shell
        .wood_limit(&loads, &q.rows, WoodRule::Variable)
        .unwrap()
        .is_none_or(|x| x.passed()));
    for (i, cap) in caps.iter().enumerate() {
        assert!(q.rows[i].len() <= cap.len());
        for (j, bar) in q.rows[i].iter().enumerate() {
            assert_eq!(bar.cover_mm, cap[j].cover_mm);
            assert!(bar.area_cm2 > 0. && bar.area_cm2 <= cap[j].area_cm2 + 1e-9);
            if j > 0 {
                close(
                    "sizing",
                    "outer row filled",
                    q.rows[i][j - 1].area_cm2,
                    cap[j - 1].area_cm2,
                    1e-9,
                    0.,
                );
            }
        }
        for (j, b) in q.strength[i].iter().enumerate() {
            assert!(q.rows[i][j].area_cm2 + 1e-9 >= b.area_cm2);
            assert_eq!(q.rows[i][j].cover_mm, b.cover_mm);
        }
    }
}
