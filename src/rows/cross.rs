//! Дополнительный контроль раскладки по совместному равновесию.
//! Обычные методы полосового подбора эти функции не вызывают.
use super::*;

/// Первое нарушение ПС1. При несходимости без подтверждённого предела
/// проверка вернёт Err, а не физическое превышение.
#[derive(Debug)]
pub struct LayeredFailure {
    pub combination: u64,
    pub sustained: bool,
    pub reverse: bool,
    pub report: layered::StrengthReport,
}

impl Shell {
    /// Контроль ПС1 для результата design. None означает, что все воздействия прошли.
    pub fn check_layered_strength(
        &self,
        d: &[Demand],
        areas: [f64; 4],
    ) -> Result<Option<LayeredFailure>, String> {
        self.check_layered_strength_rows(d, &self.single_rows(areas))
    }

    /// Проверяем только ПС1 на фактических рядах. Коррекция стены и оба знака
    /// эксцентриситета берутся из того же расчёта, что и у полос.
    pub fn check_layered_strength_rows(
        &self,
        d: &[Demand],
        rows: &RowLayout,
    ) -> Result<Option<LayeredFailure>, String> {
        if d.is_empty() {
            return Err("Нет сочетаний".into());
        }
        let (g, raw) = prepare(self, rows, d)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        let section = layered::Section::new(
            &Shell {
                second_order: true,
                ..*self
            },
            rows,
        )?;
        for c in cases {
            let other = c.reverse.get(&0).copied().unwrap_or_default();
            for (sustained, primary, second) in [
                (false, c.design[0], other[0]),
                (true, c.design_long[0], other[1]),
            ] {
                for (reverse, f) in [(false, Some(primary)), (true, second)] {
                    let Some(f) = f else { continue };
                    if f.n == [0.; 3] && f.m == [0.; 3] {
                        continue;
                    }
                    let report = section.strength_report(f, sustained).map_err(|e| {
                        format!(
                            "Сочетание {}, длительное {sustained}, обратное {reverse}: {e}",
                            c.id
                        )
                    })?;
                    if !matches!(&report,layered::StrengthReport::Equilibrium(s) if s.passed()) {
                        return Ok(Some(LayeredFailure {
                            combination: c.id,
                            sustained,
                            reverse,
                            report,
                        }));
                    }
                }
            }
        }
        Ok(None)
    }

    /// Явный добор после полосового подбора. Исходные ряды задают нижнюю
    /// границу. Используйте те же вместимости и фон, что и при подборе.
    /// Возвращаются только раскладки, прошедшие повторный контроль.
    pub fn supplement_layered_strength(
        &self,
        d: &[Demand],
        rows: &RowLayout,
        limits: &RowLayout,
        bg: [Option<Background>; 4],
    ) -> Result<RowDesign, String> {
        let fail = self.check_layered_strength_rows(d, rows)?;
        let (strength, rows) = if fail.is_none() {
            (rows.clone(), rows.clone())
        } else {
            let added =
                layered::design_above(*self, d, limits, bg, totals(rows)).or_else(|primary| {
                    // Нижняя граница влияет и на начальное приближение.
                    // Пробуем независимый старт. Принимаем его только при
                    // сохранении каждого исходного ряда уже на стадии ПС1.
                    let retry = layered::design(*self, d, limits, bg)
                        .map_err(|other| format!("{primary}. Независимый старт: {other}"))?;
                    Self::require_strength_rows(rows, &retry.strength).map_err(|_| primary)?;
                    Ok::<_, String>(retry)
                })?;
            Self::require_strength_rows(rows, &added.strength)?;
            Self::require_strength_rows(&added.strength, &added.rows)?;
            if self.check_layered_strength_rows(d, &added.rows)?.is_some() {
                return Err("Не подтверждена слоистая прочность после добора".into());
            }
            (added.strength, added.rows)
        };
        let verification = self.check_rows(d, &rows)?;
        if !verification.passed() {
            return Err("После добора не подтверждена проверка по полосам".into());
        }
        Ok(RowDesign {
            strength,
            rows,
            verification,
        })
    }
}
