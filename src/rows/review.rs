//! Дополнительные сигналы для проектировщика. Не входят в критерий сходимости НДМ.
use super::*;

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Review {
    /// Проверьте условия бетонирования стены. Автоматически γb3 не меняем.
    WallGammaB3Unity,
    /// Доля всех физических рядов от площади сечения. Проверить единицы и размещение.
    HighReinforcement {
        percent: f64,
    },
    Shear {
        id: u64,
        sustained: bool,
        demand: f64,
        limit: f64,
    },
    Torsion {
        id: u64,
        sustained: bool,
        demand: f64,
        limit: f64,
    },
    WallMinimum {
        group: usize,
        provided: f64,
        reference: f64,
    },
    CrackingMoment {
        group: usize,
        sustained: bool,
        mcrc: f64,
    },
    CrackingMomentUnknown {
        group: usize,
    },
}

impl Shell {
    // При -Rb ≤ σ₂ ≤ σ₁ ≤ 0 имеем |τxy| ≤ Rb/2. Для заданного интеграла
    // τxy экстремальный первый момент даёт эпюра ±Rb/2 с одной сменой знака.
    // Это только необходимое условие. Оба усилия берём из одного состояния.
    pub(crate) fn concrete_shear_failure(&self, d: &[Demand]) -> Option<ConcreteShearFailure> {
        self.concrete_shear_failure_by(d, |v| v[2])
    }

    /// Обе компоненты проецируются в одни оси для одного сочетания и длительности.
    pub(crate) fn concrete_shear_failure_by(
        &self,
        d: &[Demand],
        xy: impl Fn([f64; 3]) -> f64,
    ) -> Option<ConcreteShearFailure> {
        let h = self.thickness_mm;
        for c in d {
            for (sustained, f) in [(false, c.design), (true, c.design_long)] {
                let rb = CONCRETE[self.settings.concrete].1
                    * self.settings.concrete_factors.multipliers(sustained)[0];
                let n_limit = rb * h / 2.;
                let m_limit = n_limit * h / 4000.;
                let (nxy, mxy) = (xy(f.n), xy(f.m));
                if (nxy / n_limit).powi(2) + mxy.abs() / m_limit > 1. + 1e-9 {
                    return Some(ConcreteShearFailure {
                        id: c.id,
                        sustained,
                        nxy,
                        mxy,
                        n_limit,
                        m_limit,
                    });
                }
            }
        }
        None
    }

    pub(crate) fn require_concrete_shear(&self, d: &[Demand]) -> Result<(), String> {
        if let Some(v) = self.concrete_shear_failure(d) {
            return Err(format!("Сочетание {} ({}). Превышен совместный предел бетона по Nxy и Mxy. Nxy={} кН/м, Mxy={} кН·м/м, раздельные пределы {} и {}.",v.id,if v.sustained{"DL"}else{"D"},v.nxy,v.mxy,v.n_limit,v.m_limit));
        }
        Ok(())
    }

    pub(crate) fn load_warnings(&self, d: &[Demand], areas: [f64; 4]) -> Vec<Review> {
        let mut result = self.layout_warnings(areas);
        for c in d {
            for (j, f) in [c.design, c.design_long].into_iter().enumerate() {
                let sustained = j == 1;
                let id = c.id;
                let rb = CONCRETE[self.settings.concrete].1
                    * self.settings.concrete_factors.multipliers(sustained)[0];
                let limit = 0.3 * rb * self.thickness_mm;
                if f.n[2].abs() > limit + 1e-9 {
                    result.push(Review::Shear {
                        id,
                        sustained,
                        demand: f.n[2].abs(),
                        limit,
                    })
                }
                // Меньшая и большая стороны выделенного прямоугольника.
                let limit =
                    0.1 * rb * self.thickness_mm.min(1000.).powi(2) * self.thickness_mm.max(1000.)
                        / 1e6;
                if f.m[2].abs() > limit + 1e-9 {
                    result.push(Review::Torsion {
                        id,
                        sustained,
                        demand: f.m[2].abs(),
                        limit,
                    })
                }
            }
        }
        result
    }

    pub(crate) fn layout_warnings(&self, areas: [f64; 4]) -> Vec<Review> {
        let mut warnings = Vec::new();
        if self.wall.is_some() && self.settings.concrete_factors.gamma_b3 == 1. {
            warnings.push(Review::WallGammaB3Unity);
        }
        let percent = 10. * areas.iter().sum::<f64>() / self.thickness_mm;
        // Эвристика контроля ввода, не нормативный предел.
        if percent >= 10. {
            warnings.push(Review::HighReinforcement { percent });
        }
        warnings
    }

    /// Справочные проверки СП 63 для метровой полосы. Nxy в кН/м, Mxy в кН·м/м,
    /// площади в см²/м. Группы 0..3 соответствуют X−, X+, Y−, Y+.
    /// Пункт 8.1.3 здесь оценивается только для чистого одноосного изгиба.
    pub fn review_rows(&self, d: &[Demand], rows: &RowLayout) -> Result<Vec<Review>, String> {
        let (g, _) = prepare(self, rows, d)?;
        let mut result = Vec::new();
        let mut bending = [[false; 2]; 4];
        let mut compressed = false;
        for c in d {
            for (j, f) in [c.design, c.design_long].into_iter().enumerate() {
                compressed |= f.n[1] < 0.;
                if f.n == [0.; 3] && f.m[2] == 0. {
                    for i in 0..2 {
                        if f.m[i] != 0. && f.m[1 - i] == 0. {
                            bending[2 * i + usize::from(f.m[i] < 0.)][j] = true;
                        }
                    }
                }
            }
        }
        if let Some(w) = self.wall.filter(|_| compressed) {
            let ratio = w.effective_m * 1000. / g.h;
            let fraction = 0.001 + 0.0015 * ((ratio - 5.) / 20.).clamp(0., 1.);
            for group in [2, 3] {
                let provided = totals(rows)[group];
                let cover = rows[group]
                    .iter()
                    .map(|b| b.area_cm2 * b.cover_mm)
                    .sum::<f64>()
                    / provided;
                let reference = 10. * (g.h - cover) * fraction;
                if provided + 1e-9 < reference {
                    result.push(Review::WallMinimum {
                        group,
                        provided,
                        reference,
                    })
                }
            }
        }
        for (group, durations) in bending.into_iter().enumerate() {
            if !durations.contains(&true) {
                continue;
            }
            let strip = StripRows::new(rows, g.h, (group / 2) as f64 * std::f64::consts::FRAC_PI_2);
            let unit = if group % 2 == 0 { 1. } else { -1. };
            let Some((k, _)) =
                strip
                    .section(&g, true)
                    .row_crack_ray([0., unit], &strip.bars, true, None)
            else {
                result.push(Review::CrackingMomentUnknown { group });
                continue;
            };
            for (j, kind) in [Duration::Short, Duration::Sustained]
                .into_iter()
                .enumerate()
            {
                if !durations[j] {
                    continue;
                }
                let mut sec = strip.section(&g, false);
                kind.apply(&mut sec, g.settings.concrete_factors);
                if sec
                    .row_equilibrium([0., unit * k], &strip.bars, false, None)
                    .is_none()
                {
                    result.push(Review::CrackingMoment {
                        group,
                        sustained: j == 1,
                        mcrc: unit * k,
                    })
                }
            }
        }
        result.extend(self.load_warnings(d, totals(rows)));
        Ok(result)
    }
}
