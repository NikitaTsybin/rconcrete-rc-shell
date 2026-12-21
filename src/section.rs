//! Single point on a plate or wall. The four force variants are already factored.
use super::*;

/// Four force tensors of one combination in the local shell axes.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct Demand {
    pub id: u64,
    pub design: Forces,
    pub design_long: Forces,
    pub normative: Forces,
    pub normative_long: Forces,
}

#[derive(Clone, Copy)]
pub struct Shell {
    pub thickness_mm: f64,
    pub settings: Settings,
    /// Set settings.wall_height to enable the wall length correction.
    pub wall: Option<Wall>,
    /// True if geometric second-order effects are included in the supplied forces.
    pub second_order: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct Direction {
    pub combination: u64,
    pub angle_rad: f64,
}

/// All widths in mm. The crack formation ratio and width utilization are distinct.
#[derive(Default, Clone, Debug)]
pub struct CrackReport {
    pub crack_short: f64,
    pub crack_long: f64,
    /// Largest load / cracking load ratio.
    pub crack_ratio: f64,
    /// Maximum of short and long widths divided by the respective limits.
    pub utilization: f64,
    /// Combination and angle governing width utilization. None for zero widths.
    pub critical: Option<Direction>,
    pub(crate) governing_crack: u64,
}

#[derive(Debug)]
pub struct Verification {
    /// Exact supplied areas in cm²/m, bottom X, top X, bottom Y, top Y.
    pub areas: [f64; 4],
    /// First direction where admissible NDM equilibrium could not be established.
    pub strength_failure: Option<Direction>,
    /// An inconclusive serviceability solve is reported separately from a width exceedance.
    pub cracks: Result<CrackReport, String>,
    pub within_area_limits: bool,
    /// Linear wall amplification per compressed design action, including reverse eccentricities.
    pub wall_effects: Vec<WallEffect>,
}

impl Verification {
    pub fn passed(&self) -> bool {
        self.within_area_limits
            && self.strength_failure.is_none()
            && self
                .cracks
                .as_ref()
                .is_ok_and(|r| r.utilization <= 1. + 1e-8)
    }
}

impl Shell {
    pub fn plate(thickness_mm: f64, settings: Settings) -> Self {
        Self {
            thickness_mm,
            settings,
            wall: None,
            second_order: false,
        }
    }

    pub fn wall(
        thickness_mm: f64,
        mut settings: Settings,
        height_m: f64,
        effective_m: f64,
    ) -> Self {
        settings.wall_height = true;
        Self {
            thickness_mm,
            settings,
            wall: Some(Wall {
                surface: 0,
                height_m,
                effective_m,
            }),
            second_order: false,
        }
    }

    fn input(&self, demands: &[Demand]) -> Result<Input, String> {
        self.settings.validate_source()?;
        self.settings.validate(self.thickness_mm)?;
        if demands.is_empty() {
            return Err("Не заданы усилия".into());
        }
        if self.settings.wall_height && self.wall.is_none() {
            return Err("Для учёта продольного изгиба задайте параметры стены".into());
        }
        if self.wall.is_some_and(|w| {
            !w.height_m.is_finite()
                || w.height_m <= 0.
                || !w.effective_m.is_finite()
                || w.effective_m <= 0.
        }) {
            return Err("Некорректная высота или расчётная длина стены".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        let mut cases = BTreeMap::new();
        let mut combinations = Vec::with_capacity(demands.len());
        // Each supplied tensor is already combined. Identity weights preserve
        // all four variants and reuse the same wall correction as the batch API.
        for d in demands {
            if !ids.insert(d.id) {
                return Err(format!("Повторный номер сочетания {}", d.id));
            }
            let mut store = |forces| {
                let id = cases.len() as u64;
                cases.insert(id, vec![forces]);
                vec![(id, 1.)]
            };
            combinations.push(Combination {
                id: d.id,
                design: store(d.design),
                design_long: store(d.design_long),
                normative: store(d.normative),
                normative_long: store(d.normative_long),
            });
        }
        Ok(Input {
            method: Method::Ndm,
            groups: vec![Group {
                id: 1,
                displays: vec![0],
                h: self.thickness_mm,
                settings: self.settings,
                wall: self.wall,
            }],
            cases,
            combinations,
            display_count: 1,
            nonlinear_offset: self.second_order.then(|| vec![Forces::default()]),
        })
    }

    /// Size for strength, then correct for cracking and recheck strength.
    pub fn design(&self, demands: &[Demand]) -> Result<Cell, String> {
        let output = run(self.input(demands)?, Arc::default(), Arc::default())?;
        let cell = output
            .cells
            .into_iter()
            .next()
            .ok_or("Нет результата подбора")?;
        if cell.verified && cell.service_verified {
            Ok(cell)
        } else {
            Err(cell.diagnostic)
        }
    }

    /// Verify a fixed reinforcement layout by NDM with no ML, sizing or rounding.
    /// Areas must be strictly positive, in cm²/m, ordered bottom X, top X, bottom Y, top Y.
    pub fn check(&self, demands: &[Demand], areas: [f64; 4]) -> Result<Verification, String> {
        let (input, combined, wall_effects) = self.prepared(demands, areas)?;
        let group = &input.groups[0];
        let cancel = AtomicBool::new(false);
        let strength_failure = fixed_strength(group, &combined, areas, &cancel)?;
        let models = Models::for_method(Method::Ndm)?;
        let cracks =
            service_pass(&models, group, &combined, areas, &cancel).map(|(report, _)| report);
        let min = self.settings.minimum_percent * self.thickness_mm / 10.;
        let max = self
            .settings
            .maximum_percent
            .map_or(f64::INFINITY, |p| p * self.thickness_mm / 10.);
        Ok(Verification {
            areas,
            strength_failure,
            wall_effects,
            cracks,
            within_area_limits: areas.iter().all(|v| *v >= min && *v <= max),
        })
    }
}

// Shared cold check for a single section with local display index zero.
pub(super) fn fixed_strength(
    group: &Group,
    combined: &[Combined],
    areas: [f64; 4],
    cancel: &AtomicBool,
) -> Result<Option<Direction>, String> {
    let mut actions = Vec::new();
    for c in combined {
        if let Some(error) = c.wall_errors.get(&0) {
            return Err(format!("Сочетание {} · {error}", c.id));
        }
        actions.extend(c.strength(0).map(|(f, rb)| (c.id, f, rb)));
    }
    let mut checks = Vec::new();
    for angle in adaptive_angles(group, combined) {
        checks.extend(
            actions
                .iter()
                .map(|&(id, f, rb)| (angle, f.angle(angle), id, rb)),
        );
    }

    let mut seeds = vec![None; checks.len()];
    let strength_failure = strength_pass(group, &checks, actions.len(), areas, &mut seeds, cancel)?;

    Ok(strength_failure)
}

impl Input {
    /// Extract one physical section before wall amplification.
    /// The index addresses groups, not individual rendering triangles.
    pub fn section(&self, index: usize) -> Result<(Shell, Vec<Demand>), String> {
        let g = self.groups.get(index).ok_or("Нет такой группы КЭ")?;
        let i = *g.displays.first().ok_or("Нет индекса КЭ")?;
        if i >= self.display_count {
            return Err("Индекс КЭ вне диапазона".into());
        }
        let pick = |v: &Vec<Forces>| -> Result<Vec<Forces>, String> {
            if v.len() != self.display_count {
                return Err("Размеры сетки не совпадают".into());
            }
            Ok(vec![v[i]])
        };
        let shell = Shell {
            thickness_mm: g.h,
            settings: g.settings,
            wall: g.wall,
            second_order: self.nonlinear_offset.is_some(),
        };
        let mut local = g.clone();
        local.displays = vec![0];
        local.settings.wall_height = false;
        let input = Input {
            groups: vec![local],
            method: Method::Ndm,
            display_count: 1,
            combinations: self.combinations.clone(),
            cases: self
                .cases
                .iter()
                .map(|(&k, v)| pick(v).map(|a| (k, a)))
                .collect::<Result<_, _>>()?,
            nonlinear_offset: self.nonlinear_offset.as_ref().map(pick).transpose()?,
        };
        let demands = combinations(&input)?
            .into_iter()
            .map(|c| Demand {
                id: c.id,
                design: c.design[0],
                design_long: c.design_long[0],
                normative: c.norm[0],
                normative_long: c.long[0],
            })
            .collect();
        Ok((shell, demands))
    }
}

/// A one metre wide equivalent strip. Positive My stretches the bottom.
/// The two numbers in each action are N (kN) and My (kN m), with Mz = 0.
#[derive(Debug, serde::Serialize)]
pub struct Strip {
    pub areas_cm2: [f64; 2],
    pub covers_mm: [f64; 2],
    pub design: [f64; 2],
    pub design_reverse: Option<[f64; 2]>,
    pub design_long: [f64; 2],
    pub design_long_reverse: Option<[f64; 2]>,
    pub normative: [f64; 2],
    pub normative_long: [f64; 2],
    pub wall_effects: Vec<WallEffect>,
}
impl Shell {
    fn prepared(
        &self,
        demands: &[Demand],
        areas: [f64; 4],
    ) -> Result<(Input, Vec<Combined>, Vec<WallEffect>), String> {
        if areas.iter().any(|v| !v.is_finite() || *v <= 0.) {
            return Err("Укажите четыре положительные площади в см²/м".into());
        }
        let input = self.input(demands)?;
        let combined = combinations(&input)?;
        let group = &input.groups[0];
        let (combined, wall_effects) =
            if self.wall.is_some() && self.settings.wall_height && !self.second_order {
                wall::fixed(group, &combined, areas)?
            } else {
                (combined, Vec::new())
            };

        for c in &combined {
            if let Some(e) = c.wall_errors.get(&0) {
                return Err(format!("Сочетание {} · {e}", c.id));
            }
        }
        Ok((input, combined, wall_effects))
    }

    /// Resolved actions for an independent check. Do not amplify a second time.
    pub fn strip(&self, d: Demand, areas: [f64; 4], angle_rad: f64) -> Result<Strip, String> {
        if !angle_rad.is_finite() {
            return Err("Некорректный угол".into());
        }
        let (_, combined, wall_effects) = self.prepared(&[d], areas)?;
        let c = &combined[0];
        let reverse = c.reverse.get(&0).copied().unwrap_or_default();
        let (areas_cm2, covers_mm) = directional(areas, self.settings, angle_rad);
        Ok(Strip {
            areas_cm2,
            covers_mm,
            design: c.design[0].angle(angle_rad),
            design_reverse: reverse[0].map(|f| f.angle(angle_rad)),
            design_long: c.design_long[0].angle(angle_rad),
            design_long_reverse: reverse[1].map(|f| f.angle(angle_rad)),
            normative: c.norm[0].angle(angle_rad),
            normative_long: c.long[0].angle(angle_rad),
            wall_effects,
        })
    }
}
