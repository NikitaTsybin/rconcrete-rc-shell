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
    /// Если есть готовый отчёт, используйте [Self::supplement_layered_strength_if_needed].
    /// По умолчанию подтверждаем Combined, включая Вуда с переменным K.
    /// Для другого исходного метода используйте supplement_layered_strength_with_method.
    pub fn supplement_layered_strength(
        &self,
        d: &[Demand],
        rows: &RowLayout,
        limits: &RowLayout,
        bg: [Option<Background>; 4],
    ) -> Result<RowDesign, String> {
        self.supplement_layered_strength_with_method(d, rows, limits, bg, DesignMethod::Combined)
    }

    /// Ограничения исходного метода сохраняются и после слоистого добора.
    /// Для Angular дополнительных условий Вуда нет. Проверка полосами
    /// по прочности и трещинам остаётся обязательной во всех режимах.
    pub fn supplement_layered_strength_with_method(
        &self,
        d: &[Demand],
        rows: &RowLayout,
        limits: &RowLayout,
        bg: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<RowDesign, String> {
        // Произвольные ряды не содержат исходного отчёта. Если добора
        // не было, для выдачи RowDesign нужна первичная проверка полос.
        match self.supplement_layered_strength_if_needed(d, rows, limits, bg, method)? {
            Some(result) => Ok(result),
            None => self.verify_supplement(d, rows.clone(), rows.clone(), method),
        }
    }

    /// Для уже проверенной раскладки из полосового подбора. Передайте те же
    /// сечение, нагрузки, ряды, ограничения, фон и метод, что и при подборе.
    /// None означает только прохождение дополнительного контроля слоистой
    /// прочности. Сохраните исходный RowDesign вместе с разделением ПС1/ПС2.
    /// Some содержит изменённые площади и новый отчёт по всем проверкам.
    pub fn supplement_layered_strength_if_needed(
        &self,
        d: &[Demand],
        rows: &RowLayout,
        limits: &RowLayout,
        bg: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<Option<RowDesign>, String> {
        if self.check_layered_strength_rows(d, rows)?.is_none() {
            return Ok(None);
        }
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
        // Если исходная проверка не прошла, без реального прироста
        // площади нельзя считать её устранённой.
        let increased = added.rows.iter().zip(rows).any(|(after, before)| {
            after
                .iter()
                .enumerate()
                .any(|(j, r)| r.area_cm2 > before.get(j).map_or(0., |prev| prev.area_cm2))
        });
        if !increased {
            return Err("Не подтверждена слоистая прочность, площади не увеличились".into());
        }
        if self.check_layered_strength_rows(d, &added.rows)?.is_some() {
            return Err("Не подтверждена слоистая прочность после добора".into());
        }
        self.verify_supplement(d, added.strength, added.rows, method)
            .map(Some)
    }

    fn verify_supplement(
        &self,
        d: &[Demand],
        strength: RowLayout,
        rows: RowLayout,
        method: DesignMethod,
    ) -> Result<RowDesign, String> {
        let verification = self.check_rows(d, &rows)?;
        if !verification.passed() {
            return Err("После добора не подтверждена проверка по полосам".into());
        }
        let rule = match method {
            DesignMethod::Angular => None,
            DesignMethod::Classic => Some(WoodRule::Classic),
            DesignMethod::Variable | DesignMethod::Combined => Some(WoodRule::Variable),
        };
        if let Some(rule) = rule {
            if let Some(hit) = self.wood_limit(d, &rows, rule)?.filter(|v| !v.passed()) {
                let kind = match rule {
                    WoodRule::Classic => "Вуд",
                    WoodRule::Variable => "Вуд K",
                };
                let duration = if hit.sustained {
                    "длительное"
                } else {
                    "полное"
                };
                return Err(format!(
                    "{kind}: не подтверждена итоговая прочность, сочетание {}, {duration}, знак {}",
                    hit.combination, hit.sign
                ));
            }
        }
        Ok(RowDesign {
            strength,
            rows,
            verification,
        })
    }
}
