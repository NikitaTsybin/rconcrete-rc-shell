//! Независимый подбор по совместному равновесию шести компонент.
use super::*;
mod joint;
mod refined;
use crate::Background;
type Areas = [f64; 4];

pub struct Design {
    pub warnings: Vec<crate::Review>,
    pub strength: RowLayout,
    pub rows: RowLayout,
    pub long_mm: f64,
    pub short_mm: f64,
    pub critical: Option<u64>,
    pub iterations: usize,
}
struct Search<'a> {
    wall: Option<crate::wall::Prepared>,
    shell: Shell,
    demands: &'a [Demand],
    limits: &'a RowLayout,
    bg: [Option<Background>; 4],
    min: Areas,
    max: Areas,
}
fn zero(f: Load) -> bool {
    f.n == [0.; 3] && f.m == [0.; 3]
}

impl Search<'_> {
    fn layout(&self, a: Areas) -> RowLayout {
        std::array::from_fn(|i| {
            let mut left = a[i];
            let mut rows = Vec::new();
            for r in &self.limits[i] {
                let area_cm2 = left.min(r.area_cm2);
                if area_cm2 > 0. {
                    let mut b = BarRow { area_cm2, ..*r };
                    if let Some(bg) = self.bg[i].filter(|b| a[i] <= b.area_cm2 + 1e-10) {
                        b.diameter_mm = Some(bg.diameter_mm)
                    }
                    rows.push(b);
                }
                left -= area_cm2;
            }
            rows
        })
    }
    fn section(&self, a: Areas) -> Result<Section, String> {
        Section::new(
            &Shell {
                second_order: true,
                ..self.shell
            },
            &self.layout(a),
        )
    }
    // Повторно используем только расчёт устойчивости стены из основной библиотеки.
    // Вертикальная арматура на каждой грани должна располагаться в одном ряду.
    fn corrected(&self, i: usize, a: Areas) -> Result<[(Load, bool); 4], String> {
        let d = self.demands[i];
        let mut out = [
            (d.design, false),
            (d.design_long, true),
            (Load::default(), false),
            (Load::default(), true),
        ];
        if let Some(wall) = &self.wall {
            if d.design.n[1] < 0. || d.design_long.n[1] < 0. {
                for (k, effect) in wall.moments(i, a)?.into_iter().enumerate() {
                    if let Some(my) = effect {
                        out[k].0 = if k % 2 == 1 { d.design_long } else { d.design };
                        out[k].0.m[1] = my;
                    }
                }
            }
        }
        Ok(out)
    }
    fn check_strength(&self, a: Areas, indices: &[usize], fast: bool) -> Result<(), usize> {
        let Some(&first) = indices.first() else {
            return Ok(());
        };
        let Ok(s) = self.section(a) else {
            return Err(first);
        };
        for &i in indices {
            let Ok(loads) = self.corrected(i, a) else {
                return Err(i);
            };
            for (f, long) in loads {
                if zero(f) {
                    continue;
                }
                let passed = if fast {
                    let stage = if long {
                        Stage::Sustained
                    } else {
                        Stage::Design
                    };
                    s.newton(
                        s.target(f).unwrap(),
                        s.material(stage),
                        [-0.005, -0.005, 0., 0., 0., 0.],
                    )
                    .is_some_and(|x| x.passed())
                } else {
                    matches!(s.strength_report(f,long),Ok(StrengthReport::Equilibrium(x)) if x.passed())
                };
                if !passed {
                    return Err(i);
                }
            }
        }
        Ok(())
    }
    // Предиктор: продлеваем упругий участок арматуры, чтобы и за пределом
    // текучести получить оценку дефицита по каждой группе. Если текучесть
    // не достигнута, найденное решение точно соответствует исходным диаграммам.
    fn predict(&self, a: Areas, idx: &[usize]) -> Result<(Areas, [Option<usize>; 4]), String> {
        let s = self.section(a)?;
        let mut next = a;
        let mut ids = [None; 4];
        for &i in idx {
            let cases = match self.corrected(i, a) {
                Ok(v) => v,
                Err(e) => {
                    // Устойчивость определяется фактическими площадями Y.
                    // Проверяем доступный остаток каждой грани, даже если
                    // предложенное увеличение на 40 % в него не помещается.
                    if a[2] >= self.max[2] && a[3] >= self.max[3] {
                        return Err(e);
                    }
                    for j in 2..4 {
                        let trial = (a[j] * 1.4).min(self.max[j]);
                        if trial > next[j] {
                            next[j] = trial;
                            ids[j] = Some(i);
                        }
                    }
                    continue;
                }
            };
            for (f, long) in cases {
                if zero(f) {
                    continue;
                }
                let stage = if long {
                    Stage::Sustained
                } else {
                    Stage::Design
                };
                let m = s.material(stage);
                let e = Material {
                    rs: 1e8,
                    rsc: 1e8,
                    ..m
                };
                let goal = s.target(f)?;
                let trial = s
                    .newton(goal, e, [-0.005, -0.005, 0., 0., 0., 0.])
                    .or_else(|| s.newton(goal, e, s.steel_seed(goal)));
                if trial.as_ref().is_some_and(|v| {
                    v.passed()
                        && s.rows.iter().all(|b| {
                            let stress = b.strain(v.q) * 200.;
                            stress >= -m.rsc && stress <= m.rs
                        })
                }) {
                    continue;
                }
                // Задействование площадки текучести допустимо.
                if trial
                    .as_ref()
                    .is_some_and(|v| s.newton(goal, m, v.q).is_some_and(|r| r.passed()))
                {
                    continue;
                }
                let mut inc = [1_f64; 4];
                if let Some(v) = &trial {
                    for b in &s.rows {
                        let val = 200. * b.strain(v.q);
                        let ratio = (val / m.rs).max(-val / m.rsc);
                        if ratio > 1. {
                            inc[b.group] = inc[b.group].max((ratio * 1.012).clamp(1.025, 5.));
                        }
                    }
                }
                if inc == [1.; 4] {
                    if s.solve(goal, stage, None).is_some_and(|r| r.passed()) {
                        continue;
                    }
                    inc = [1.20; 4];
                }
                for j in 0..4 {
                    if a[j] * inc[j] > next[j] {
                        next[j] = a[j] * inc[j];
                        ids[j] = Some(i);
                    }
                }
            }
        }
        Ok((next, ids))
    }
    fn adjust(&self, a: Areas, mut next: Areas) -> Result<Areas, String> {
        for (v, cap) in next.iter_mut().zip(self.max) {
            *v = v.min(cap);
        }
        if next == a {
            // Активная группа заполнена. Рост остальных может изменить
            // равновесие, после чего повторно проверим все сочетания.
            next = std::array::from_fn(|j| (a[j] * 1.12).min(self.max[j]));
        }
        if next == a {
            return Err("Исчерпан диапазон подбора".into());
        }
        Ok(next)
    }
    fn run(&self) -> Result<Design, String> {
        let mut a = self.min;
        let u: Vec<_> = (0..self.demands.len())
            .filter(|&i| {
                let d = self.demands[i];
                !zero(d.design) || !zero(d.design_long)
            })
            .collect();
        let mut active = Vec::new();
        let mut iterations = 0;
        for _ in 0..24 {
            iterations += 1;
            let (next, ids) = self.predict(a, &u)?;
            // Прогноз по упругой стали может завысить требуемую площадь.
            // На пределе всех групп допустимость решает полная проверка ПС1 ниже.
            if next == a || a == self.max {
                break;
            }
            for i in ids.into_iter().flatten() {
                if !active.contains(&i) {
                    active.push(i);
                }
            }
            a = self.adjust(a, next)?;
        }
        // Уточняем раскладку по определяющим сочетаниям. Проверяем всю
        // огибающую после уменьшения. Новый нарушитель пополняет рабочий набор.
        let mut best = a;
        if !u.is_empty() {
            if let Err(i) = self.check_strength(a, &u, false) {
                return Err(format!(
                    "ПС1: не подтверждено сочетание {}",
                    self.demands[i].id
                ));
            }
            for _ in 0..4 {
                let mut trial = best;
                for j in 0..4 {
                    if trial[j] <= self.min[j] + 0.015 {
                        continue;
                    }
                    let mut low = self.min[j];
                    let mut high = trial[j];
                    for step in 0..8 {
                        let mut b = trial;
                        b[j] = if step == 0 { low } else { (low + high) * 0.5 };
                        if self.check_strength(b, &active, true).is_ok() {
                            high = b[j];
                        } else {
                            low = b[j];
                        }
                        if high - low <= 0.015 {
                            break;
                        }
                    }
                    trial[j] = high;
                }
                if trial == best {
                    break;
                }
                match self.check_strength(trial, &u, false) {
                    Ok(()) => {
                        best = trial;
                        break;
                    }
                    Err(i) if !active.contains(&i) => active.push(i),
                    Err(_) => break,
                }
            }
        }
        let (candidate, search) = self.joint_strength(best, &active, &u);
        let original = self.finish_candidates(candidate, best, &u, iterations);
        let alternate =
            search.and_then(|s| self.refine_if_needed(best, candidate, &u, s, original.is_err()));
        // ПС2 может изменить порядок вариантов по расходу. Сравниваем
        // готовые раскладки, сохраняя свой минимум ПС1 для каждой.
        if let Some(b) = alternate {
            if let Ok(other) = self.finish(b, &u, iterations) {
                if original
                    .as_ref()
                    .ok()
                    .is_none_or(|d| refined::sum(&other) < refined::sum(d) - 1e-6)
                {
                    return Ok(other);
                }
            }
        }
        original
    }
    fn finish_candidates(
        &self,
        candidate: Areas,
        best: Areas,
        u: &[usize],
        iterations: usize,
    ) -> Result<Design, String> {
        let trial = self.finish(candidate, u, iterations);
        // Добор может только увеличивать площади. Пока новый итог не больше
        // исходной прочности, исходная раскладка заведомо не выиграет.
        let total = |d: &Design| d.rows.iter().flatten().map(|b| b.area_cm2).sum::<f64>();
        if candidate == best
            || trial
                .as_ref()
                .is_ok_and(|v| total(v) <= best.iter().sum::<f64>() + 1e-9)
        {
            return trial;
        }
        let reserve = self.finish(best, u, iterations);
        match (trial, reserve) {
            (Ok(a), Ok(b)) => Ok(if total(&b) < total(&a) - 1e-9 { b } else { a }),
            (Ok(a), Err(_)) | (Err(_), Ok(a)) => Ok(a),
            (Err(a), Err(b)) => Err(format!("После уточнения {a}. Исходный подбор {b}")),
        }
    }
    fn finish(&self, best: Areas, u: &[usize], mut iterations: usize) -> Result<Design, String> {
        let mut saved = None;
        let mut coupled = None;
        let mut retried = false;
        let mut a = best;
        let strength = self.layout(a);
        let conventional = (|| -> Result<Design, String> {
            for pass in 0..24 {
                iterations += 1;
                let s = self.section(a)?;
                let mut next = a;
                let mut long_mm = 0_f64;
                let mut short_mm = 0_f64;
                let mut ratio = 0.;
                let mut critical = None;
                let mut active = Vec::new();
                let mut use_refined = pass == 0;
                for (index, d) in self.demands.iter().enumerate() {
                    if zero(d.normative) && zero(d.normative_long) {
                        continue;
                    }
                    let service = s.service(d.normative, d.normative_long);
                    let Ok(v) = service else {
                        use_refined = false;
                        next = std::array::from_fn(|j| next[j].max(a[j] * 1.16));
                        break;
                    };
                    long_mm = long_mm.max(v.long_mm);
                    short_mm = short_mm.max(v.short_mm);
                    if v.utilization > ratio {
                        critical = Some(d.id);
                        ratio = v.utilization;
                    }
                    if v.passed() {
                        continue;
                    }
                    let mut raised = false;
                    for w in &v.rows {
                        let j = w.row.group;
                        let k = (w.long_mm / s.settings.acrcl).max(w.short_mm / s.settings.acrcsh);
                        if k > 1. + 1e-8 {
                            next[j] = next[j].max(a[j] * (1. + 0.90 * (k - 1.)).clamp(1.008, 2.));
                            raised = true;
                        }
                    }
                    if !raised {
                        next = std::array::from_fn(|j| next[j].max(a[j] * 1.1));
                    }
                    if use_refined {
                        if v.overstress {
                            use_refined = false;
                        } else {
                            active.push((index, v));
                        }
                    }
                }
                if next != a {
                    if let Some(d) = use_refined
                        .then(|| self.polish(best, u, active, iterations))
                        .flatten()
                    {
                        // Дальнейший пропорциональный добор не может опуститься
                        // ниже первого шага, ограниченного вместимостью рядов.
                        let floor = (0..4).map(|j| next[j].min(self.max[j])).sum::<f64>();
                        if refined::sum(&d) <= floor + 1e-9 {
                            return Ok(d);
                        }
                        saved = Some(d);
                    }
                    a = self.adjust(a, next)?;
                    continue;
                }
                if let Some(i) = (a != best)
                    .then(|| self.check_strength(a, u, false).err())
                    .flatten()
                {
                    if !retried {
                        retried = true;
                        coupled = self.coupled_top_up(best, u, i, iterations);
                    }
                    let (mut raise, _) = self.predict(a, &[i])?;
                    if raise == a {
                        raise = a.map(|x| x * 1.05);
                    }
                    a = self.adjust(a, raise)?;
                    continue;
                }
                if !s.within_area_limits {
                    return Err("Нарушены ограничения площадей".into());
                }
                return Ok(Design {
                    warnings: self.shell.layout_warnings(a),
                    strength,
                    rows: self.layout(a),
                    long_mm,
                    short_mm,
                    critical,
                    iterations,
                });
            }
            Err("ПС2: не удалось подтвердить итоговую раскладку".into())
        })();
        // Даже при неудаче уточнения сохраняем прежний резерв.
        if let Some(new) = coupled {
            if saved
                .as_ref()
                .is_none_or(|d| refined::sum(&new) < refined::sum(d))
            {
                saved = Some(new);
            }
        }
        match (saved, conventional) {
            (Some(d), Ok(old)) if refined::sum(&old) <= refined::sum(&d) + 1e-9 => Ok(old),
            (Some(d), _) => Ok(d),
            (None, r) => r,
        }
    }
}
/// Подбор по шести усилиям. Порядок групп X−, X+, Y−, Y+.
/// Для каждого ряда задайте вместимость в см²/м и отступ от своей грани.
/// Ряды заполняются по порядку. Последняя вместимость может быть бесконечной.
pub fn design(
    shell: Shell,
    demands: &[Demand],
    limits: &RowLayout,
    bg: [Option<Background>; 4],
) -> Result<Design, String> {
    design_above(shell, demands, limits, bg, [0.; 4])
}

pub(crate) fn design_above(
    shell: Shell,
    demands: &[Demand],
    limits: &RowLayout,
    bg: [Option<Background>; 4],
    floor: Areas,
) -> Result<Design, String> {
    let mut min = [0.; 4];
    let mut max = [0.; 4];
    if demands.is_empty() {
        return Err("Нет сочетаний".into());
    }
    // Для расчёта устойчивости и проверки геометрии берём реальные привязки.
    let mut shell = shell;
    let s = &mut shell.settings;
    [s.asbx, s.astx, s.asby, s.asty] =
        std::array::from_fn(|i| limits[i].first().map_or(f64::NAN, |r| r.cover_mm));
    shell.settings.validate(shell.thickness_mm)?;
    if shell.settings.wall_height && shell.wall.is_none() && !shell.second_order {
        return Err("Для учёта высоты используйте Shell::wall".into());
    }
    let mut ids = std::collections::BTreeSet::new();
    if demands.iter().any(|d| !ids.insert(d.id)) {
        return Err("Повторяется номер сочетания".into());
    }
    for i in 0..4 {
        if let Some(b) = bg[i] {
            if !(b.area_cm2.is_finite()
                && b.area_cm2 > 0.
                && (6.0..=40.).contains(&b.diameter_mm)
                && limits[i].first().is_some_and(|r| r.area_cm2 >= b.area_cm2))
            {
                return Err("Проверьте площадь и диаметр фона".into());
            }
        }
        if limits[i].is_empty()
            || limits[i]
                .windows(2)
                .any(|p| !p[0].area_cm2.is_finite() || p[0].cover_mm > p[1].cover_mm)
            || limits[i].iter().any(|b| {
                !(b.area_cm2 > 0.
                    && b.cover_mm > 0.
                    && b.cover_mm < shell.thickness_mm / 2.
                    && (6.0..=40.).contains(&b.diameter_mm.unwrap_or(shell.settings.diameter_mm)))
            })
        {
            return Err("Неверные параметры рядов".into());
        }
        if shell.wall.is_some()
            && !shell.second_order
            && i >= 2
            && limits[i]
                .iter()
                .any(|r| r.cover_mm != limits[i][0].cover_mm)
        {
            return Err(
                "Для устойчивости пока поддерживается одна отметка вертикальных рядов на грань"
                    .into(),
            );
        }
        min[i] = (shell.thickness_mm * shell.settings.minimum_percent / 10.)
            .max(bg[i].map_or(0., |b| b.area_cm2))
            .max(floor[i]);
        max[i] = shell
            .settings
            .area_limit(shell.thickness_mm)
            .min(limits[i].iter().map(|b| b.area_cm2).sum());
        if min[i] <= 0. || min[i] > max[i] {
            return Err("Проверьте минимальные и максимальные площади".into());
        }
    }
    let search = Search {
        wall: crate::wall::Prepared::new(&shell, demands)?,
        shell,
        demands,
        limits,
        bg,
        min,
        max,
    };
    let sec = search.section(min)?;
    for d in demands {
        for f in [d.design, d.design_long, d.normative, d.normative_long] {
            sec.target(f)?;
        }
    }
    search.run()
}
