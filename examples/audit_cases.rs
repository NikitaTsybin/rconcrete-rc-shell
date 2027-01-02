//! Audit driver: JSON lines in -> JSON lines out.
use rconcrete_rc_shell::{
    layered, BarRow, CrackPath, Demand, Forces, RowLayout, Settings, Shell, WoodRule,
};
use serde_json::{json, Value};
use std::io::{BufRead, Write};
fn f3(v: &Value) -> [f64; 3] {
    std::array::from_fn(|i| v[i].as_f64().unwrap())
}
fn fo(v: &Value) -> Forces {
    Forces {
        n: f3(&v["n"]),
        m: f3(&v["m"]),
    }
}
fn sol(s: &layered::Solution) -> Value {
    json!({"q": s.q, "res": s.residual, "ce": s.compression_exceeded, "se": s.steel_exceeded})
}
fn main() {
    let mode = std::env::args().nth(1).unwrap_or("strip".into());
    if mode == "lay-full" {
        layered::displacement(layered::Displacement::Full);
    }
    let path = match std::env::args().nth(2).as_deref() {
        Some("fixed") => CrackPath::FixedN,
        None | Some("ray") => CrackPath::Proportional,
        _ => panic!("Выберите путь ray или fixed"),
    };
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in std::io::stdin().lock().lines() {
        let c: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let mut st = Settings {
            concrete: c["concrete"].as_u64().unwrap() as usize,
            steel: c["steel"].as_u64().unwrap() as usize,
            crack_path: path,
            minimum_percent: 0.01,
            ..Default::default()
        };
        let h = c["h"].as_f64().unwrap();
        let rows: RowLayout = std::array::from_fn(|i| {
            c["rows"][i]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| BarRow {
                    cover_mm: r[0].as_f64().unwrap(),
                    area_cm2: r[1].as_f64().unwrap(),
                    diameter_mm: Some(r[2].as_f64().unwrap()),
                })
                .collect()
        });
        st.asbx = rows[0][0].cover_mm;
        st.astx = rows[1][0].cover_mm;
        st.asby = rows[2][0].cover_mm;
        st.asty = rows[3][0].cover_mm;
        st.diameter_mm = rows[0][0].diameter_mm.unwrap();
        if c["eccentricity"] == "add" {
            st.wall_eccentricity = rconcrete_rc_shell::WallEccentricity::Add;
        }
        let shell = if let Some(w) = c["wall"].as_array() {
            Shell::wall(h, st, w[0].as_f64().unwrap(), w[1].as_f64().unwrap())
        } else {
            Shell::plate(h, st)
        };
        let d = [Demand {
            id: 1,
            design: fo(&c["d"]),
            design_long: fo(&c["dl"]),
            normative: fo(&c["s"]),
            normative_long: fo(&c["sl"]),
        }];
        let t = std::time::Instant::now();
        let mut r = json!({"id": c["id"]});
        if mode == "strip" {
            match shell.check_rows(&d, &rows) {
                Err(e) => {
                    r["err"] = json!(e);
                }
                Ok(v) => {
                    r["strength"] = match v.strength_failure {
                        Some(q) => json!(q.angle_rad.to_degrees()),
                        None => Value::Null,
                    };
                    match &v.cracks {
                        Ok(k) => {
                            r["cr"] = json!({"s": k.crack_short, "l": k.crack_long, "r": k.crack_ratio, "u": k.utilization,
                            "a": k.critical.map(|q| q.angle_rad.to_degrees())})
                        }
                        Err(e) => r["cerr"] = json!(e),
                    }
                    r["passed"] = json!(v.passed());
                    r["wall"] = json!(v.wall_effects);
                    if rows.iter().all(|x| x.len() == 1)
                        && rows
                            .iter()
                            .flatten()
                            .all(|b| b.diameter_mm == rows[0][0].diameter_mm)
                    {
                        let a = std::array::from_fn(|i| rows[i][0].area_cm2);
                        let w = shell.check(&d, a).unwrap();
                        r["same"] = json!(
                            w.strength_failure.is_some() == v.strength_failure.is_some()
                                && w.cracks
                                    .as_ref()
                                    .ok()
                                    .map(|k| (k.crack_short, k.crack_long))
                                    == v.cracks
                                        .as_ref()
                                        .ok()
                                        .map(|k| (k.crack_short, k.crack_long))
                        );
                    }
                }
            }
            r["t"] = json!(t.elapsed().as_secs_f64());
            for (n, rule) in [("wc", WoodRule::Classic), ("wv", WoodRule::Variable)] {
                r[n] = match shell.wood_limit(&d, &rows, rule) {
                    Err(e) => json!({"err": e}),
                    Ok(None) => Value::Null,
                    Ok(Some(w)) => {
                        json!({"ok": w.passed(), "k": w.k, "sign": w.sign, "long": w.sustained})
                    }
                };
            }
        } else if mode == "design" {
            let mut sh = shell;
            sh.settings.minimum_percent = 0.1;
            match sh.design(&d) {
                Err(e) => {
                    r["err"] = json!(e);
                }
                Ok(x) => {
                    r["areas"] = json!(x.areas);
                    r["sa"] = json!(x.strength_areas);
                    r["ver"] = json!([x.verified, x.service_verified]);
                    r["cw"] = json!([x.crack_short, x.crack_long]);
                    r["dia"] = json!(st.diameter_mm);
                }
            }
            r["t"] = json!(t.elapsed().as_secs_f64());
        } else {
            match layered::Section::new(&shell, &rows) {
                Err(e) => {
                    r["err"] = json!(e);
                }
                Ok(s) => {
                    for (n, f, l) in [
                        ("full", d[0].design, false),
                        ("long", d[0].design_long, true),
                    ] {
                        r[n] = match s.strength_report(f, l) {
                            Ok(layered::StrengthReport::Exhausted(limit)) => {
                                let governs = match limit.governing {
                                    layered::Governing::Concrete { angle_rad, face } => {
                                        json!({"material":"concrete","face":face,"angle":angle_rad})
                                    }
                                    layered::Governing::Steel { group, index } => {
                                        json!({"material":"steel","group":group,"index":index})
                                    }
                                };
                                json!({"limit":{"lambda":limit.lambda,"upper_lambda":limit.upper_lambda,"utilization":limit.utilization(),"governing":governs,"lower":sol(&limit.admissible),"upper":sol(&limit.exceeded)}})
                            }
                            Ok(layered::StrengthReport::Equilibrium(x)) => {
                                let mut v = sol(&x);
                                let g = s.resultants(
                                    x.q,
                                    if l {
                                        layered::Stage::Sustained
                                    } else {
                                        layered::Stage::Design
                                    },
                                );
                                v["n"] = json!(g.n);
                                v["m"] = json!(g.m);
                                v
                            }
                            Err(e) => json!({"err": e}),
                        };
                    }
                    r["service"] = match s.service(d[0].normative, d[0].normative_long) {
                        Err(e) => json!({"err": e}),
                        Ok(v) => {
                            let ck = |c: &Option<layered::Crack>| {
                                c.as_ref().map(|c| json!({"lambda": c.lambda, "axial_only": c.axial_only, "face": c.face, "angle": c.angle_rad, "before": sol(&c.before), "after": sol(&c.after)}))
                            };
                            json!({"full": sol(&v.full), "sus": sol(&v.sustained), "cf": ck(&v.crack_full), "cs": ck(&v.crack_sustained),
                              "long": v.long_mm, "short": v.short_mm, "over": v.overstress, "u": v.utilization,
                              "rows": v.rows.iter().map(|x| json!([x.row.group, x.row.index, x.full.width, x.sustained.width, x.long_mm, x.short_mm])).collect::<Vec<_>>() })
                        }
                    };
                }
            }
            r["t"] = json!(t.elapsed().as_secs_f64());
        }
        writeln!(out, "{r}").unwrap();
    }
}
