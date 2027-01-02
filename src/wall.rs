//! Linear wall stability on a one-metre strip, SP 63.13330.2018 §8.1.15.
use super::*;
type Areas = [f64; 4];

#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct WallEffect {
    pub combination: u64,
    pub long_term: bool,
    pub reverse: bool,
    pub compression_kn_m: f64,
    pub m0_kn_m_per_m: f64,
    pub d_kn_m2: f64,
    pub ncr_kn_m: f64,
    pub eta: f64,
    pub my_kn_m_per_m: f64,
}

const KS_ES: f64 = 0.7 * 200_000_000.;

fn steel(g: &Group, a: Areas) -> f64 {
    let arm = |cover: f64| (g.h * 0.5 - cover) / 1000.;
    // Es in kN/m². Convert cm²/m to m² for the strip. Only local Y bars.
    KS_ES * 1e-4 * (a[2] * arm(g.settings.asby).powi(2) + a[3] * arm(g.settings.asty).powi(2))
}

struct Bend {
    ci: usize,
    long: bool,
    reverse: bool,
    n: f64,
    m0: f64,
    db: f64,
}

// Copy one display per combination, never the mesh. Reuse that storage
// across trial areas, always amplifying immutable first-order moments.
struct Section {
    combined: Vec<Combined>,
    bends: Vec<Bend>,
    factor: f64,
    ds_ref: f64,
}
impl Section {
    fn new(g: &Group, raw: &[Combined]) -> Result<Self, String> {
        g.settings.validate_source()?;
        g.settings.validate(g.h)?;
        let w = g.wall.ok_or("Не заданы параметры стены")?;
        if ![w.height_m, w.effective_m]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        {
            return Err("Некорректная высота или расчётная длина стены".into());
        }
        let i = g.displays[0];
        let mut bends = vec![];
        let mut combined = Vec::with_capacity(raw.len());
        for (ci, c) in raw.iter().enumerate() {
            let long = c.design_long[i];
            let mut reverse = [None; 2];
            for (k, f) in [c.design[i], long].into_iter().enumerate() {
                let n = -f.n[1];
                if n <= 1e-8 {
                    continue;
                }
                let both = w.both_signs(g, f);
                if both {
                    reverse[k] = Some(f);
                }
                for other in [false, true] {
                    if other && !both {
                        continue;
                    }
                    let sign = if other || (!both && f.m[1] < 0.) {
                        -1.
                    } else {
                        1.
                    };
                    let (m0, db) = w.first_order(g, f, long, sign, false);
                    bends.push(Bend {
                        ci,
                        long: k == 1,
                        reverse: other,
                        n,
                        m0,
                        db,
                    });
                }
            }
            combined.push(Combined {
                id: c.id,
                design: vec![c.design[i]],
                design_long: vec![long],
                norm: vec![c.norm[i]],
                long: vec![c.long[i]],
                reverse: if reverse.iter().any(Option::is_some) {
                    BTreeMap::from([(0, reverse)])
                } else {
                    BTreeMap::new()
                },
                wall_errors: BTreeMap::new(),
            });
        }
        Ok(Self {
            combined,
            bends,
            ds_ref: KS_ES * (g.h / 1000.).powi(3) / 12.,
            factor: std::f64::consts::PI.powi(2) / w.effective_m.powi(2),
        })
    }
    fn validate_steel(&self, ds: f64) -> Result<(), String> {
        if !ds.is_finite() || ds < 0. || ds >= self.ds_ref {
            return Err("Проверьте момент инерции вертикальной арматуры и размеры стены".into());
        }
        Ok(())
    }

    fn effect(&self, b: &Bend, ds: f64) -> Result<WallEffect, String> {
        let id = self.combined[b.ci].id;
        // I_sy / I_gross = ds / ds_ref. Remove the concrete contribution
        // at the same Y rows as the steel term, per load combination.
        let d = b.db * (1. - ds / self.ds_ref) + ds;
        let cr = self.factor * d;
        if !cr.is_finite() || cr <= b.n {
            return Err(format!(
                "Сочетание {} · Продольный изгиб: N = {:.2} кН/м, Ncr = {:.2} кН/м",
                id, b.n, cr
            ));
        }
        let eta = 1. / (1. - b.n / cr);
        let my = b.m0 * eta;
        if !my.is_finite() {
            return Err("Некорректный момент стены".into());
        }
        Ok(WallEffect {
            combination: id,
            long_term: b.long,
            reverse: b.reverse,
            compression_kn_m: b.n,
            m0_kn_m_per_m: b.m0,
            d_kn_m2: d,
            ncr_kn_m: cr,
            eta,
            my_kn_m_per_m: my,
        })
    }

    fn update(&mut self, ds: f64, mut report: impl FnMut(WallEffect)) -> Result<(), String> {
        self.validate_steel(ds)?;
        for b in &self.bends {
            let effect = self.effect(b, ds)?;
            let c = &mut self.combined[b.ci];
            let f = if b.reverse {
                c.reverse.get_mut(&0).unwrap()[usize::from(b.long)]
                    .as_mut()
                    .unwrap()
            } else if b.long {
                &mut c.design_long[0]
            } else {
                &mut c.design[0]
            };
            f.m[1] = effect.my_kn_m_per_m;
            report(effect);
        }
        Ok(())
    }
}

// Immutable first-order actions for all trials of one layered design.
// Evaluate only the requested combination. Never amplify a previous trial.
pub(crate) struct Prepared(Model);
enum Model {
    Linear(Box<(Group, Section)>),
    SecondOrder(Vec<Combined>),
}
impl Prepared {
    pub(crate) fn new(shell: &Shell, demands: &[Demand]) -> Result<Option<Self>, String> {
        if shell.wall.is_none() || !shell.settings.wall_height {
            return Ok(None);
        }
        let input = shell.input(demands)?;
        let raw = combinations(&input)?;
        if shell.second_order {
            // The input already contains P-Δ. Minimum/Add still require
            // eccentricity and, where applicable, the reverse moment.
            for c in &raw {
                if let Some(err) = c.wall_errors.get(&0) {
                    return Err(format!("Сочетание {} · {err}", c.id));
                }
            }
            return Ok(Some(Self(Model::SecondOrder(raw))));
        }
        let group = input.groups[0].clone();
        let section = Section::new(&group, &raw)?;
        Ok(Some(Self(Model::Linear(Box::new((group, section))))))
    }

    pub(crate) fn moments(&self, i: usize, a: Areas) -> Result<[Option<f64>; 4], String> {
        match &self.0 {
            Model::SecondOrder(raw) => {
                let c = &raw[i];
                let r = c.reverse.get(&0).copied().unwrap_or_default();
                Ok([
                    Some(c.design[0].m[1]),
                    Some(c.design_long[0].m[1]),
                    r[0].map(|f| f.m[1]),
                    r[1].map(|f| f.m[1]),
                ])
            }
            Model::Linear(_) => Ok(self.effects(i, a)?.map(|v| v.map(|w| w.my_kn_m_per_m))),
        }
    }

    pub(crate) fn effects(&self, i: usize, a: Areas) -> Result<[Option<WallEffect>; 4], String> {
        let Model::Linear(model) = &self.0 else {
            return Ok([None; 4]);
        };
        let (group, section) = model.as_ref();
        let ds = steel(group, a);
        section.validate_steel(ds)?;
        let mut out = [None; 4];
        let bends = &section.bends;
        let begin = bends.partition_point(|b| b.ci < i);
        for b in bends[begin..].iter().take_while(|b| b.ci == i) {
            out[usize::from(b.long) + 2 * usize::from(b.reverse)] = Some(section.effect(b, ds)?);
        }
        Ok(out)
    }
}

pub(super) fn fixed(
    g: &Group,
    raw: &[Combined],
    a: Areas,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    fixed_ds(g, raw, steel(g, a))
}

pub(super) fn fixed_rows(
    g: &Group,
    raw: &[Combined],
    iy_m4: f64,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    pr::bump(pr::Wall);
    let _wall = pr::span(pr::WallNs);
    fixed_ds(g, raw, KS_ES * iy_m4)
}

fn fixed_ds(
    g: &Group,
    raw: &[Combined],
    ds: f64,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    let mut s = Section::new(g, raw)?;
    let mut effects = vec![];
    s.update(ds, |e| effects.push(e))?;
    Ok((s.combined, effects))
}

use crate::layered::profile as pr;
