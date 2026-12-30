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
    /// При заданной стене обязателен wall_height. Для подготовленных усилий задайте second_order.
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
    /// Largest resolved load / cracking load ratio. Zero if no crack forms.
    pub crack_ratio: f64,
    /// Maximum of short and long widths divided by the respective limits.
    pub utilization: f64,
    /// Максимум |Es εs| / Rs,ser до ограничения напряжений по диаграмме.
    pub steel_utilization: f64,
    /// Определяющее сочетание и угол по ширине или перегрузке стали.
    pub critical: Option<Direction>,
    // Дополнительное условие общей проверки. Хранится в закрытой части
    // успешного отчёта, чтобы не менять публичные поля Verification 0.6.2.
    pub(crate) shear_failure: Option<ConcreteShearFailure>,
    pub(crate) governing_crack: u64,
}

/// Нарушение необходимого условия равновесия ортогонально армированной оболочки.
/// Nxy в кН/м, Mxy в кН·м/м. Пределы даны при нулевой второй компоненте.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConcreteShearFailure {
    pub id: u64,
    pub sustained: bool,
    pub nxy: f64,
    pub mxy: f64,
    pub n_limit: f64,
    pub m_limit: f64,
}

#[derive(Debug)]
pub struct Verification {
    pub warnings: Vec<Review>,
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

impl CrackReport {
    pub fn overstress(&self) -> bool {
        self.steel_utilization > 1. + 1e-7
    }

    // Не оптимизируем неиспользованный запас стали по ПС2.
    pub(crate) fn criterion(&self) -> f64 {
        if self.overstress() {
            self.utilization.max(self.steel_utilization)
        } else {
            self.utilization
        }
    }
}
impl Verification {
    /// Дополнительный предел ПС1 при завершённом расчёте ПС2.
    /// При ошибке ПС2 используйте Shell::check_concrete_shear независимо.
    pub fn concrete_shear_failure(&self) -> Option<ConcreteShearFailure> {
        self.cracks.as_ref().ok()?.shear_failure
    }
    pub fn passed(&self) -> bool {
        self.within_area_limits
            && self.strength_failure.is_none()
            && self.concrete_shear_failure().is_none()
            && self
                .cracks
                .as_ref()
                .is_ok_and(|r| r.criterion() <= 1. + 1e-8)
    }
}

impl Shell {
    /// Проверка совместного предела Nxy и Mxy без расчёта трещин.
    /// Предполагает, что арматура параллельна X или Y. Для произвольных
    /// рядов используйте GroupPlan::check_strength, который учитывает углы.
    pub fn check_concrete_shear(
        &self,
        d: &[Demand],
    ) -> Result<Option<ConcreteShearFailure>, String> {
        combinations(&self.input(d)?)?;
        Ok(self.concrete_shear_failure(d))
    }
    /// Копия сочетания без Mxy в S и SL плиты. Для стен возвращает исходные усилия.
    /// Нечисловые моменты оставляем для диагностики при проверке ввода.
    pub fn without_plate_crack_mxy(&self, mut d: Demand) -> Demand {
        if self.wall.is_none() {
            for f in [&mut d.normative, &mut d.normative_long] {
                if f.m[2].is_finite() {
                    f.m[2] = 0.;
                }
            }
        }
        d
    }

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

    pub(crate) fn validate_wall_mode(&self) -> Result<(), String> {
        match (self.wall.is_some(), self.settings.wall_height) {
            (false,true) => Err("Для учёта продольного изгиба задайте параметры стены".into()),
            (true,false) => Err("Задана стена при wall_height=false. Используйте Shell::wall или включите wall_height. Для уже учтённых эффектов второго порядка задайте second_order=true.".into()),
            _=>Ok(())
        }
    }

    pub(super) fn input(&self, demands: &[Demand]) -> Result<Input, String> {
        self.settings.validate_source()?;
        self.settings.validate(self.thickness_mm)?;
        if demands.is_empty() {
            return Err("Не заданы усилия".into());
        }
        self.validate_wall_mode()?;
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
            nonlinear_offset: None,
            second_order: Some(self.second_order),
        })
    }

    /// Size for strength, then correct for cracking and recheck strength.
    pub fn design(&self, demands: &[Demand]) -> Result<Cell, String> {
        self.design_with_method(demands, DesignMethod::default())
    }

    /// Verify a fixed reinforcement layout by NDM without sizing or rounding.
    /// Areas must be strictly positive, in cm²/m, ordered bottom X, top X, bottom Y, top Y.
    pub fn check(&self, demands: &[Demand], areas: [f64; 4]) -> Result<Verification, String> {
        self.check_rows(demands, &self.single_rows(areas))
    }
}

impl Input {
    pub(super) fn validate_combination_ids(&self) -> Result<(), String> {
        let mut ids = std::collections::BTreeSet::new();
        for c in &self.combinations {
            if !ids.insert(c.id) {
                return Err(format!("Повторный номер сочетания {}", c.id));
            }
        }
        Ok(())
    }

    /// Extract one physical section before wall amplification.
    /// The index addresses groups, not individual rendering triangles.
    pub fn section(&self, index: usize) -> Result<(Shell, Vec<Demand>), String> {
        self.validate_combination_ids()?;
        self.section_with_validated_ids(index)
    }

    // В DesignJob номера проверены один раз до запуска расчёта всех групп.
    pub(super) fn section_with_validated_ids(
        &self,
        index: usize,
    ) -> Result<(Shell, Vec<Demand>), String> {
        let g = self.groups.get(index).ok_or("Нет такой группы КЭ")?;
        g.validate_aliases(self)?;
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
            second_order: self.includes_second_order(),
        };
        shell.validate_wall_mode()?;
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
            second_order: self.second_order,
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

impl Shell {
    /// First-stage sizing for an outer-row proposal. This excludes the crack check.
    pub fn strength_proposal(&self, demands: &[Demand]) -> Result<Cell, String> {
        let mut job = DesignJob::new(self.input(demands)?, Arc::default(), Arc::default())?;
        job.step()?;
        let cell = job.finish().cells.into_iter().next().unwrap();
        if cell.verified {
            Ok(cell)
        } else {
            Err(cell.diagnostic)
        }
    }
}
