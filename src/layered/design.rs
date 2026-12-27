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
// Только для одного вызова run. При второй траектории оптимизатора
// часть проб совпадает с первой. Для тех же площадей, РСУ, длительности
// и знака момента повторяется только результат фиксированного старта.
#[derive(Default)]
struct ColdStarts {
    values: std::collections::HashMap<([u64; 4], usize, usize), Option<Solution>>,
}
impl ColdStarts {
    fn get(
        &mut self,
        a: Areas,
        i: usize,
        k: usize,
        solve: impl FnOnce() -> Option<Solution>,
    ) -> Option<Solution> {
        let key = (a.map(f64::to_bits), i, k);
        if let Some(v) = self.values.get(&key) {
            return v.clone();
        }
        let v = solve();
        if self.values.len() < 128 {
            self.values.insert(key, v.clone());
        }
        v
    }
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
    fn check_strength(&self, a: Areas, indices: &[usize]) -> Result<(), usize> {
        self.check_from(a, indices, None, None, None)
    }
    fn check_from(
        &self,
        a: Areas,
        indices: &[usize],
        mut probes: Option<&mut ColdStarts>,
        mut seeds: Option<&mut [[Option<State>; 4]]>,
        mut deferred: Option<&mut bool>,
    ) -> Result<(), usize> {
        let Some(&first) = indices.first() else {
            return Ok(());
        };
        let Ok(s) = self.section(a) else {
            return Err(first);
        };
        let mut checked = std::collections::HashSet::new();
        for (slot, &i) in indices.iter().enumerate() {
            let Ok(loads) = self.corrected(i, a) else {
                return Err(i);
            };
            for (k, (f, long)) in loads.into_iter().enumerate() {
                if zero(f) {
                    continue;
                }
                // Полная проверка не зависит от старта. Ключ составляем после
                // поправки момента стены и различаем D и DL. На быстрых пробах
                // сохраняем индивидуальную историю каждого РСУ.
                if probes.is_none() && !checked.insert((long, load_key(f))) {
                    continue;
                }
                let passed = if let Some(cache) = probes.as_deref_mut() {
                    let stage = if long {
                        Stage::Sustained
                    } else {
                        Stage::Design
                    };
                    let goal = s.target(f).map_err(|_| i)?;
                    let m = s.material(stage);
                    // При повторном поиске используем только допустимое состояние
                    // того же РСУ, длительности и знака момента. Усилия, жёсткость
                    // и пределы вычисляем заново для фактических площадей.
                    let seed = seeds.as_deref().and_then(|v| v[slot][k]);
                    let cold = [-0.005, -0.005, 0., 0., 0., 0.];
                    let sol = seed
                        .and_then(|q| s.reduction_equilibrium(goal, m, q))
                        .or_else(|| cache.get(a, i, k, || s.reduction_equilibrium(goal, m, cold)))
                        .or_else(|| {
                            seeds
                                .as_ref()
                                .and_then(|_| s.reduction_equilibrium(goal, m, s.steel_seed(goal)))
                        });
                    // Отмечаем несходимость до первого допустимого старта.
                    // При перепроверке границы разрешаем полный поиск, даже
                    // если за время отсрочки появился тёплый старт.
                    let sol = sol.or_else(|| {
                        seeds.as_ref()?;
                        if let Some(pending) = deferred.as_deref_mut() {
                            *pending = seed.is_none();
                            None
                        } else {
                            s.solve(goal, stage, None)
                        }
                    });
                    if let Some(ok) = sol.filter(|x| x.passed()) {
                        if let Some(saved) = seeds.as_deref_mut() {
                            saved[slot][k] = Some(ok.q);
                        }
                        true
                    } else {
                        false
                    }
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
        let mut seen = std::collections::HashSet::new();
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
                // Максимумы обновляются строго при росте. Для равных
                // воздействий определяющим остаётся первое сочетание.
                if zero(f) || !seen.insert((long, load_key(f))) {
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
        if !u.is_empty() {
            if let Err(i) = self.check_strength(a, &u) {
                return Err(format!(
                    "ПС1: не подтверждено сочетание {}",
                    self.demands[i].id
                ));
            }
        }
        let mut probes = ColdStarts::default();
        let (best, ids) = self.reduce(a, active.clone(), &u, false, &mut probes);
        let (original, unresolved) = self.optimize(best, &ids, &u, iterations, false);
        // Вторая траектория нужна при конкуренции РСУ и неподтверждённой
        // экономии на первой. Отказ добора оставляет резерв доступным.
        if !self.needs_restart(active.len(), original.as_ref().ok(), unresolved) {
            return original;
        }
        let (other, ids) = self.reduce(a, active, &u, true, &mut probes);
        let (next, _) = self.optimize(other, &ids, &u, iterations, true);
        match (original, next) {
            (Ok(a), Ok(b)) => Ok(if refined::sum(&b) < refined::sum(&a) - 1e-6 {
                b
            } else {
                a
            }),
            (Ok(a), _) | (_, Ok(a)) => Ok(a),
            (Err(e), _) => Err(e),
        }
    }
    fn needs_restart(&self, count: usize, first: Option<&Design>, unresolved: bool) -> bool {
        if count < 2 {
            return false;
        }
        let Some(first) = first else {
            return true;
        };
        unresolved && refined::sum(first) > self.min.iter().sum::<f64>() + 1e-6
    }

    fn reduce(
        &self,
        a: Areas,
        mut active: Vec<usize>,
        u: &[usize],
        retry: bool,
        probes: &mut ColdStarts,
    ) -> (Areas, Vec<usize>) {
        let mut best = a;
        if !u.is_empty() {
            for _ in 0..4 {
                let mut seeds = retry.then(|| vec![[None; 4]; active.len()]);
                let mut trial = best;
                for j in 0..4 {
                    if trial[j] <= self.min[j] + 0.015 {
                        continue;
                    }
                    let mut low = self.min[j];
                    let mut high = trial[j];
                    // Несходимость на грубых пробах ещё не означает, что
                    // площадь недостаточна. Пока увеличиваем её, запоминаем
                    // такие границы. При первом успехе либо в конце интервала
                    // уточняем их от ближайшей к дальней, до первого отказа.
                    let mut pending = Vec::new();
                    for step in 0..8 {
                        let mut b = trial;
                        b[j] = if step == 0 { low } else { (low + high) * 0.5 };
                        let mut unresolved = false;
                        let ok = self
                            .check_from(
                                b,
                                &active,
                                Some(probes),
                                seeds.as_deref_mut(),
                                Some(&mut unresolved),
                            )
                            .is_ok();
                        if ok {
                            high = b[j];
                        } else {
                            if unresolved {
                                pending.push((low, b[j]));
                            } else {
                                pending.clear();
                            }
                            low = b[j];
                        }
                        if ok || step == 7 || high - low <= 0.015 {
                            while let Some((prev, x)) = pending.pop() {
                                b[j] = x;
                                if self
                                    .check_from(
                                        b,
                                        &active,
                                        Some(probes),
                                        seeds.as_deref_mut(),
                                        None,
                                    )
                                    .is_err()
                                {
                                    pending.clear();
                                    break;
                                }
                                high = x;
                                low = prev;
                            }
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
                match self.check_strength(trial, u) {
                    Ok(()) => {
                        best = trial;
                        break;
                    }
                    Err(i) if !active.contains(&i) => active.push(i),
                    Err(_) => break,
                }
            }
        }
        (best, active)
    }
    fn optimize(
        &self,
        best: Areas,
        active: &[usize],
        u: &[usize],
        iterations: usize,
        retry: bool,
    ) -> (Result<Design, String>, bool) {
        let (candidate, search) = self.joint_strength(best, active, u, retry);
        let original = self.finish_candidates(candidate, best, u, iterations);
        // Используем тот же сигнал, что и при уточнении активных ограничений.
        // Он вычисляется до ПС2, иначе добавки из-за трещин маскируют сходимость ПС1.
        let unresolved = search.as_ref().is_some_and(|s| s.needed(candidate, false));
        let alternate = search
            .and_then(|s| self.refine_if_needed(best, candidate, u, s, original.is_err(), retry));
        // ПС2 может изменить порядок вариантов по расходу. Сравниваем
        // готовые раскладки, сохраняя свой минимум ПС1 для каждой.
        if let Some(b) = alternate {
            if let Ok(other) = self.finish(b, u, iterations) {
                if original
                    .as_ref()
                    .ok()
                    .is_none_or(|d| refined::sum(&other) < refined::sum(d) - 1e-6)
                {
                    return (Ok(other), unresolved);
                }
            }
        }
        (original, unresolved)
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
                let mut sweep = service::ServiceSweep::new(&s);
                for (index, d) in self.demands.iter().enumerate() {
                    if zero(d.normative) && zero(d.normative_long) {
                        continue;
                    }
                    let service = sweep.service(d.normative, d.normative_long);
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
                    .then(|| self.check_strength(a, u).err())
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
    // Одинаковое множество сочетаний обрабатываем в одном порядке.
    // Для стен Y закреплена. Для плит используем порядок осей полосовой модели.
    let mut sorted;
    let demands = if demands.is_sorted_by_key(|d| d.id) {
        demands
    } else {
        sorted = demands.to_vec();
        sorted.sort_unstable_by_key(|d| d.id);
        &sorted
    };
    if shell.wall.is_none()
        && crate::design::axis_order(limits, &bg, demands)
            .then_with(|| floor[0].total_cmp(&floor[2]))
            .then_with(|| floor[1].total_cmp(&floor[3]))
            .is_gt()
    {
        let mut loads = demands.to_vec();
        loads.iter_mut().for_each(crate::design::exchange_loads);
        let mut limits = limits.clone();
        let mut bg = bg;
        let mut floor = floor;
        limits.rotate_left(2);
        bg.rotate_left(2);
        floor.rotate_left(2);
        let mut result = design_ordered(shell, &loads, &limits, bg, floor)?;
        result.strength.rotate_left(2);
        result.rows.rotate_left(2);
        return Ok(result);
    }
    design_ordered(shell, demands, limits, bg, floor)
}

fn design_ordered(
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
    shell.validate_wall_mode()?;
    if demands.windows(2).any(|p| p[0].id == p[1].id) {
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

#[cfg(test)]
mod probe_tests {
    use super::*;
    #[test]
    fn cold_start_reuse_requires_identical_areas_case_and_sign() {
        let mut memo = ColdStarts::default();
        let a = [3., 3., 3., 3.];
        assert!(memo.get(a, 2, 1, || None).is_none());
        assert!(memo.get(a, 2, 1, || panic!("Повторный вызов")).is_none());
        let solved = || {
            Some(Solution {
                q: [0.; 6],
                residual: 0.,
                compression_exceeded: false,
                steel_exceeded: false,
            })
        };
        assert!(memo.get(a, 2, 0, solved).is_some());
        assert!(memo.get(a, 2, 3, solved).is_some());
        assert!(memo.get(a, 1, 1, solved).is_some());
        for j in 0..4 {
            let mut changed = a;
            changed[j] += 1e-12;
            assert!(memo.get(changed, 2, 1, solved).is_some());
        }
    }
}
