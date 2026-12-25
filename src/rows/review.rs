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
                let sustained = j == 1;
                let id = c.id;
                let rb = CONCRETE[g.settings.concrete].1
                    * g.settings.concrete_factors.multipliers(sustained)[0];
                let limit = 0.3 * rb * g.h;
                if f.n[2].abs() > limit + 1e-9 {
                    result.push(Review::Shear {
                        id,
                        sustained,
                        demand: f.n[2].abs(),
                        limit,
                    })
                }
                // Меньшая и большая стороны выделенного прямоугольника.
                let limit = 0.1 * rb * g.h.min(1000.).powi(2) * g.h.max(1000.) / 1e6;
                if f.m[2].abs() > limit + 1e-9 {
                    result.push(Review::Torsion {
                        id,
                        sustained,
                        demand: f.m[2].abs(),
                        limit,
                    })
                }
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
            let strip = StripRows::new(
                rows,
                g.h,
                (group / 2) as f64 * std::f64::consts::FRAC_PI_2,
                g.settings.diameter_mm,
            );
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
        result.extend(self.layout_warnings(totals(rows)));
        Ok(result)
    }
}
