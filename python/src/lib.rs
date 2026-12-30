//! Адаптер Python. Все расчётные решения принимает основной крейт.
use pyo3::{exceptions::PyValueError, prelude::*};
use rconcrete_rc_shell::{
    layered::{
        self,
        oriented::{GroupPlan, Layer, OrientedSection},
        Solution, Stage,
    },
    Background, Demand, DesignMethod, Forces, RowLayout, Settings, Shell,
};
use serde::Deserialize;
use serde_json::{json, Value};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Wall {
    height_m: f64,
    effective_m: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Model {
    thickness_mm: f64,
    #[serde(default)]
    settings: Settings,
    wall: Option<Wall>,
    #[serde(default)]
    second_order: bool,
}
impl Model {
    fn build(self) -> Shell {
        let mut s = if let Some(w) = self.wall {
            Shell::wall(self.thickness_mm, self.settings, w.height_m, w.effective_m)
        } else {
            Shell::plate(self.thickness_mm, self.settings)
        };
        s.second_order = self.second_order;
        s
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Pair {
    id: u64,
    design: Forces,
    design_long: Forces,
    normative: Option<Forces>,
    normative_long: Option<Forces>,
}
fn loads(input: Vec<Pair>, service: bool) -> Result<Vec<Demand>, String> {
    if input.is_empty() {
        return Err("Нет сочетаний".into());
    }
    input
        .into_iter()
        .map(|p| {
            if service && (p.normative.is_none() || p.normative_long.is_none()) {
                return Err(format!(
                    "Для ПС2 нужны normative и normative_long в сочетании {}",
                    p.id
                ));
            }
            Ok(Demand {
                id: p.id,
                design: p.design,
                design_long: p.design_long,
                normative: p.normative.unwrap_or_default(),
                normative_long: p.normative_long.unwrap_or_default(),
            })
        })
        .collect()
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Extra {
    source_id: u32,
    limit_cm2: f64,
    id: u32,
    cover_mm: f64,
    diameter_mm: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Mesh {
    area_cm2: f64,
    diameter_mm: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields, tag = "op", rename_all = "snake_case")]
enum Request {
    Groups {
        shell: Model,
        layers: Vec<Layer>,
        demands: Vec<Pair>,
        second_rows: Vec<Extra>,
        areas: Option<Vec<f64>>,
    },
    Strength {
        shell: Model,
        layers: Vec<Layer>,
        load: Forces,
        long: bool,
    },
    Resultants {
        shell: Model,
        layers: Vec<Layer>,
        q: [f64; 6],
        long: bool,
    },
    DesignRows {
        shell: Model,
        demands: Vec<Pair>,
        limits: RowLayout,
        method: String,
        background: [Option<Mesh>; 4],
    },
    CheckRows {
        shell: Model,
        demands: Vec<Pair>,
        rows: RowLayout,
        method: String,
    },
}
fn state(s: &Solution) -> Value {
    json!({"passed":s.passed(),"q":s.q,"residual":s.residual,"compression_exceeded":s.compression_exceeded,"steel_exceeded":s.steel_exceeded})
}
fn verification(v: &rconcrete_rc_shell::Verification) -> Value {
    let cracks = match &v.cracks {
        Ok(c) => {
            json!({"long_mm":c.crack_long,"short_mm":c.crack_short,"utilization":c.utilization,"steel_utilization":c.steel_utilization})
        }
        Err(e) => json!({"error":e}),
    };
    json!({"passed":v.passed(),"areas":v.areas,"cracks":cracks,"within_area_limits":v.within_area_limits,"warnings":v.warnings,
           "strength_failure":v.strength_failure.map(|f|json!({"id":f.combination,"angle_rad":f.angle_rad})),
           "shear_failure":v.concrete_shear_failure().map(|f|json!({"id":f.id,"sustained":f.sustained,"nxy":f.nxy,"mxy":f.mxy,"n_limit":f.n_limit,"m_limit":f.m_limit}))})
}
fn evaluate(req: Request) -> Result<Value, String> {
    match req {
        Request::Groups {
            shell,
            layers,
            demands,
            second_rows,
            areas,
        } => {
            let mut plan = GroupPlan::new(&shell.build(), &layers)?;
            for e in second_rows {
                plan = plan.with_second_row(
                    e.source_id,
                    e.limit_cm2,
                    e.id,
                    e.cover_mm,
                    e.diameter_mm,
                )?;
            }
            let d = loads(demands, false)?;
            let ids: Vec<_> = plan.groups().iter().map(|g| g.id).collect();
            if let Some(x) = areas {
                let physical = plan.layout(&x)?;
                let error = plan.check_strength(&d, &x).err();
                Ok(
                    json!({"passed":error.is_none(),"error":error,"group_ids":ids,"areas":x,"layers":physical}),
                )
            } else {
                let r = plan.design_strength(&d)?;
                let x: Vec<_> = r.areas.values().copied().collect();
                Ok(
                    json!({"group_ids":ids,"areas":x,"layers":r.layers,"total_cm2":r.total_cm2,"trials":r.trials}),
                )
            }
        }
        Request::Strength {
            shell,
            layers,
            load,
            long,
        } => {
            let sec = OrientedSection::new(&shell.build(), &layers)?;
            let sol = sec.strength(load, long)?;
            let mut output = state(&sol);
            output["strains"] = json!(sec.strains(sol.q));
            Ok(output)
        }
        Request::Resultants {
            shell,
            layers,
            q,
            long,
        } => {
            let sec = OrientedSection::new(&shell.build(), &layers)?;
            let stage = if long {
                Stage::Sustained
            } else {
                Stage::Design
            };
            let f = sec.resultants(q, stage);
            let d = sec.derivatives(q, stage);
            Ok(
                json!({"n":f.n,"m":f.m,"strains":sec.strains(q),"jacobian":d.state,"bar_derivatives":d.bars}),
            )
        }
        Request::DesignRows {
            shell,
            demands,
            limits,
            method,
            background,
        } => {
            let s = shell.build();
            let d = loads(demands, true)?;
            let bg = background.map(|r| {
                r.map(|v| Background {
                    area_cm2: v.area_cm2,
                    diameter_mm: v.diameter_mm,
                })
            });
            if method == "layered" {
                let r = layered::design(s, &d, &limits, bg)?;
                return Ok(
                    json!({"strength":r.strength,"rows":r.rows,"long_mm":r.long_mm,"short_mm":r.short_mm,"critical":r.critical,"warnings":r.warnings,"iterations":r.iterations}),
                );
            }
            let alg = match method.as_str() {
                "combined" => DesignMethod::Combined,
                "classic" => DesignMethod::Classic,
                "variable" => DesignMethod::Variable,
                "angular" => DesignMethod::Angular,
                _ => return Err(format!("Неизвестный метод {method}")),
            };
            let r = s.design_rows_with_method(&d, &limits, bg, alg)?;
            Ok(
                json!({"strength":r.strength,"rows":r.rows,"verification":verification(&r.verification)}),
            )
        }
        Request::CheckRows {
            shell,
            demands,
            rows,
            method,
        } => {
            let s = shell.build();
            let d = loads(demands, true)?;
            match method.as_str() {
                "strip" => Ok(verification(&s.check_rows(&d, &rows)?)),
                "layered" => {
                    let sec = layered::Section::new(&s, &rows)?;
                    let mut checks = vec![];
                    let mut passed = true;
                    let mut ids = std::collections::BTreeSet::new();
                    for c in d {
                        if !ids.insert(c.id) {
                            return Err("Повторяется номер сочетания".into());
                        }
                        let r = sec.check(c)?;
                        passed &= r.passed();
                        checks.push(json!({"id":c.id,"passed":r.passed(),"full":state(&r.full),"sustained":state(&r.sustained),"within_area_limits":r.within_area_limits,"long_mm":r.service.long_mm,"short_mm":r.service.short_mm,"utilization":r.service.utilization,"overstress":r.service.overstress}));
                    }
                    Ok(json!({"passed":passed,"checks":checks}))
                }
                _ => Err(format!("Неизвестная проверка {method}")),
            }
        }
    }
}

#[pyfunction]
fn calculate(py: Python<'_>, request: String) -> PyResult<String> {
    py.detach(move || {
        let r: Request = serde_json::from_str(&request).map_err(|e| e.to_string())?;
        evaluate(r).map(|v| v.to_string())
    })
    .map_err(PyValueError::new_err)
}
#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("DEFAULT_SETTINGS", json!(Settings::default()).to_string())?;
    m.add(
        "ROTATION_CASES",
        include_str!("../../tests/data/rotated_uls.json"),
    )?;
    m.add_function(wrap_pyfunction!(calculate, m)?)?;
    Ok(())
}
