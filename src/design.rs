//! Production orchestration for one metre of shell. Each solve owns its cache.
use crate::rows::{allocate_capped, apply_background, totals, with_crack_cache, RowStudy};
use crate::*;

const LOCAL: &[f64] = &[5., 4., 2., 1., 0.5, 0.2, 0.1];
const WIDE: &[f64] = &[0., 7., 3., 1.5, 0.7, 0.35, 0.15, 0.06];
const RESTART: &[f64] = &[4., 2., 1., 0.5, 0.2, 0.08];
// Round to hundredths, ties to even. FMA recovers the sign of the error
// when multiplication rounds a nearby value to an exact half-integer.
fn round_area(v: f64) -> f64 {
    let x = v * 100.;
    if x.fract() == 0.5 {
        let residual = v.mul_add(100., -x);
        if residual > 0. {
            return x.ceil() / 100.;
        }
        if residual < 0. {
            return x.floor() / 100.;
        }
    }
    x.round_ties_even() / 100.
}

fn sum(r: &RowLayout) -> f64 {
    totals(r).iter().sum()
}
fn nonzero(f: Forces) -> bool {
    f.n != [0.; 3] || f.m != [0.; 3]
}

struct Plan<'a> {
    symmetric: bool,
    shell: &'a Shell,
    limits: &'a RowLayout,
    background: [Option<Background>; 4],
    method: DesignMethod,
    uls: Vec<Demand>,
    sls: Vec<Demand>,
    tracker: std::cell::RefCell<rows::Tracker>,
    wood: std::cell::RefCell<Vec<(RowLayout, bool)>>,
}
impl Plan<'_> {
    fn make(&self, a: [f64; 4]) -> Option<RowLayout> {
        for (i, &area) in a.iter().enumerate() {
            if area > self.limits[i].iter().map(|b| b.area_cm2).sum::<f64>() + 1e-8
                || area > self.shell.settings.maximum_area(self.shell.thickness_mm) + 1e-8
            {
                return None;
            }
        }
        let amounts = std::array::from_fn(|i| {
            if let Some(bg) = self.background[i] {
                if a[i] <= bg.area_cm2 + 1e-10 {
                    return (bg.area_cm2 * 100.).floor() as u32;
                }
            }
            (a[i] * 100. + 1e-8).floor() as u32
        });
        let mut rows = allocate_capped(
            self.limits,
            amounts,
            self.shell.settings.maximum_area(self.shell.thickness_mm),
        );
        apply_background(&mut rows, self.background);
        rows::fits(&rows, self.shell.thickness_mm).then_some(rows)
    }

    fn accepts(&self, rows: &RowLayout) -> Result<bool, String> {
        let rule = match self.method {
            DesignMethod::Classic => Some(WoodRule::Classic),
            DesignMethod::Variable | DesignMethod::Combined => Some(WoodRule::Variable),
            DesignMethod::Angular => None,
        };

        if let Some(rule) = rule {
            let known = self
                .wood
                .borrow()
                .iter()
                .find(|(r, _)| r == rows)
                .map(|x| x.1);
            let pass = match known {
                Some(b) => b,
                None => {
                    let b = !self
                        .shell
                        .wood_limit(&self.uls, rows, rule)?
                        .is_some_and(|x| !x.passed());
                    self.wood.borrow_mut().push((rows.clone(), b));
                    b
                }
            };
            if !pass {
                return Ok(false);
            }
        }
        if matches!(self.method, DesignMethod::Angular | DesignMethod::Combined) {
            return Ok(self
                .tracker
                .borrow_mut()
                .check(self.shell, &self.uls, rows, false)?
                .is_none());
        }
        Ok(true)
    }
    fn angular_result(&self, rows: &RowLayout) -> Result<Option<Direction>, String> {
        self.tracker
            .borrow_mut()
            .check(self.shell, &self.uls, rows, true)
    }
    fn improve(
        &self,
        rows: &RowLayout,
        start: &RowLayout,
        radii: &[f64],
        restart: bool,
    ) -> Option<RowLayout> {
        let proposal = table::during_search(|| {
            self.shell.joint_pass(
                self.method,
                &self.uls,
                self.limits,
                self.background,
                start,
                radii,
            )
        })
        .ok()?;
        if sum(&proposal) >= sum(start) - 0.0099
            || sum(&proposal) >= sum(rows) - 0.0099
            || !self.accepts(&proposal).ok()?
        {
            return None;
        }
        if restart && self.angular_result(&proposal).ok()?.is_some() {
            return None;
        }
        Some(proposal)
    }
    fn needs_angular_confirmation(&self) -> bool {
        matches!(self.method, DesignMethod::Angular | DesignMethod::Combined)
    }

    fn strength(&self) -> Result<RowLayout, String> {
        let rows = self.adaptive_strength()?;
        if self.needs_angular_confirmation() {
            return self.guard(rows, None).map(|p| p.0);
        }
        Ok(rows)
    }

    fn adaptive_strength(&self) -> Result<RowLayout, String> {
        let mut rows = self.propose_strength()?;
        if self.needs_angular_confirmation() && self.angular_result(&rows)?.is_some() {
            // Repeat without screening. In this path each accepted ULS trial
            // is validated at principal angles and refined local peaks.
            let mut best = self.shell.initial_strength(
                &self.uls,
                self.limits,
                self.background,
                self.method,
            )?;
            self.repair_direction(totals(&rows), &mut best);
            rows = best;
        }
        if self.method == DesignMethod::Combined && self.background.iter().any(Option::is_some) {
            self.finish_rounding(&mut rows);
        }
        if let Some(q) = self
            .equal_candidates(&rows)
            .into_iter()
            .find(|q| self.confirmed(q))
        {
            return Ok(q);
        }
        Ok(rows)
    }

    // Если исходные данные полностью совпадают, у осей нет физического
    // приоритета. Равные площади являются только кандидатами для проверки.
    fn equal_candidates(&self, rows: &RowLayout) -> Vec<RowLayout> {
        if !self.symmetric || rows[..2] == rows[2..] {
            return Vec::new();
        }
        let a = totals(rows);
        let options = |i: usize| {
            let (x, y) = (a[i], a[i + 2]);
            if x == y {
                return vec![x];
            }
            let mid = 50. * (x + y);
            let mut v = vec![
                (mid + 1e-8).floor() / 100.,
                (mid - 1e-8).ceil() / 100.,
                x.max(y),
            ];
            v.retain(|&s| s >= x.min(y) - 1e-10 && s <= x.max(y) + 1e-10);
            v.dedup();
            v
        };
        let mut candidates = Vec::new();
        for x in options(0) {
            for y in options(1) {
                if let Some(q) = self.make([x, y, x, y]) {
                    candidates.push(q);
                }
            }
        }
        candidates.sort_by(|x, y| sum(x).total_cmp(&sum(y)));
        candidates
    }

    fn confirmed(&self, rows: &RowLayout) -> bool {
        self.accepts(rows).unwrap_or(false) && matches!(self.angular_result(rows), Ok(None))
    }

    // The true area of a background mesh lies between hundredths. A transfer
    // of one unit can therefore save less than 0.01 and remove a whole group
    // of supplementary bars. Compare actual areas after allocating the rows.
    fn finish_rounding(&self, best: &mut RowLayout) {
        use crate::rows::{units, ROUNDING_WINDOW};
        let min = (self.shell.thickness_mm * self.shell.settings.minimum_percent * 10. - 1e-8)
            .ceil()
            / 100.;
        let floor = self
            .background
            .map(|bg| bg.map_or(min, |b| min.max(b.area_cm2)));
        let cost = sum(best);
        let excess = cost - floor.iter().sum::<f64>();
        if excess <= 1e-8 {
            return;
        }
        if excess < ROUNDING_WINDOW {
            // Exhaust the small region skipped by the continuous optimizer.
            let mut candidates = vec![floor];
            for i in 0..4 {
                let first = units(floor[i]);
                let last = units(floor[i] + excess);
                for j in 0..candidates.len() {
                    let mut a = candidates[j];
                    for n in first + 1..=last {
                        a[i] = n as f64 / 100.;
                        if a.iter().sum::<f64>() >= cost - 1e-8 {
                            break;
                        }
                        candidates.push(a);
                    }
                }
            }
            let mut layouts: Vec<_> = candidates
                .into_iter()
                .filter_map(|a| self.make(a))
                .filter(|r| sum(r) < cost - 1e-8)
                .collect();
            layouts.sort_by(|x, y| sum(x).total_cmp(&sum(y)));
            if let Some(found) = layouts.into_iter().find(|r| self.confirmed(r)) {
                *best = found;
            }
            return;
        }
        // Joint steps round several free groups upwards together. Try
        // removing that slack one group at a time, retaining all checks.
        let mut areas = totals(best);
        for i in 0..4 {
            let mut lo = units(floor[i]);
            let hi = units(areas[i]);
            if hi <= lo {
                continue;
            }
            let trial = |n: u32| {
                let mut a = areas;
                a[i] = n as f64 / 100.;
                self.make(a).filter(|r| self.confirmed(r))
            };
            let mut high = hi - 1;
            let Some(mut found) = trial(high) else {
                continue;
            };
            while lo < high {
                let mid = lo + (high - lo) / 2;
                if let Some(r) = trial(mid) {
                    found = r;
                    high = mid;
                } else {
                    lo = mid + 1;
                }
            }
            if sum(&found) < sum(best) - 1e-8 {
                *best = found;
                areas = totals(best);
            }
        }
    }

    // Keep an inexpensive near-miss. Try the smallest extra area in each
    // free group, always checking the actual layout and all final angles.
    fn repair_direction(&self, seed: [f64; 4], best: &mut RowLayout) {
        let valid = |a| {
            let r = self.make(a)?;
            self.confirmed(&r).then_some(r)
        };
        for i in 0..4 {
            let budget = sum(best) - seed.iter().sum::<f64>();
            let max = self.limits[i]
                .iter()
                .map(|b| b.area_cm2)
                .sum::<f64>()
                .min(self.shell.settings.maximum_area(self.shell.thickness_mm));
            let start = (100. * seed[i] + 1e-8).floor() as u32;
            let cap = ((seed[i] + budget - 1e-8).min(max) * 100.).floor() as u32;
            if cap <= start {
                continue;
            }
            let test = |units: u32| {
                let mut a = seed;
                a[i] = units as f64 / 100.;
                valid(a)
            };
            let (mut lo, mut hi) = (start, cap);
            let Some(mut found) = test(hi) else {
                continue;
            };
            while hi - lo > 1 {
                let mid = lo + (hi - lo) / 2;
                if let Some(v) = test(mid) {
                    hi = mid;
                    found = v;
                } else {
                    lo = mid;
                }
            }
            if sum(&found) < sum(best) - 1e-8 {
                *best = found;
            }
        }
    }

    fn propose_strength(&self) -> Result<RowLayout, String> {
        let solve = || {
            self.shell
                .initial_strength(&self.uls, self.limits, self.background, self.method)
        };
        let mut rows = match table::during_search(solve) {
            Ok(r) if self.accepts(&r).unwrap_or(false) => r,
            _ => solve().map_err(|e| {
                format!(
                    "{e} при пределе {} см²/м",
                    self.shell.settings.maximum_area(self.shell.thickness_mm)
                )
            })?,
        };
        if !self.accepts(&rows)? {
            return Err("Проверка прочности исходной раскладки не пройдена".into());
        }
        if self.method != DesignMethod::Combined {
            return Ok(rows);
        }
        for radii in [&[0.][..], LOCAL, WIDE] {
            if let Some(next) = self.improve(&rows, &rows, radii, false) {
                rows = next;
            }
        }
        // Feasible regions can be disconnected. Test different allocations
        // between faces and directions, using only this section's actions.
        let a = totals(&rows);
        let min = self.shell.thickness_mm * self.shell.settings.minimum_percent / 10.;
        if a.iter().all(|&v| v <= min + 1e-8) {
            return Ok(rows);
        }
        let mut starts = Vec::new();
        for (weights, offset) in [
            ([1.; 4], 1.5),
            ([1.25, 1.25, 0.78, 0.78], 0.65),
            ([0.78, 0.78, 1.25, 1.25], 0.65),
            ([1.07, 1.07, 0.42, 1.04], 0.4),
            ([1.07, 1.07, 1.04, 0.42], 0.4),
            ([1.04, 0.42, 1.07, 1.07], 0.4),
            ([0.42, 1.04, 1.07, 1.07], 0.4),
        ] {
            starts.push(std::array::from_fn(|i| a[i] * weights[i] + offset));
        }
        starts.push([sum(&rows) / 4. * 1.08; 4]);
        for start in starts {
            // Round the original value directly at the decimal boundary.
            // Multiplication by 100 can accidentally create a binary tie.
            let Some(seed) = self.make(start.map(|v| round_area(v).max(min))) else {
                continue;
            };
            if let Some(next) = self.improve(&rows, &seed, RESTART, true) {
                rows = next;
            }
        }
        Ok(rows)
    }
    // Допустимый добор по одной грани может быть намного дороже
    // пропорционального роста от раскладки ПС1. Ограничиваем поиск
    // текущей стоимостью и проверяем фактические ряды после округления.
    fn service(&self, base: &RowLayout) -> Result<(RowLayout, Verification), String> {
        let mut best = self.directed_service(base)?;
        let start = totals(base);
        let budget = sum(&best.0) - sum(base);
        if budget < 0.015 {
            return Ok(best);
        }
        let caps: [f64; 4] = std::array::from_fn(|i| self.group_cap(i) as f64 / 100.);
        let candidate = |scale: f64| {
            self.make(std::array::from_fn(|i| {
                (start[i] * scale).min(caps[i]).max(start[i])
            }))
        };
        let mut lo = 1.;
        let mut hi = 1. + (budget - 1e-7) / sum(base);
        // Начинаем у верхней границы доступного бюджета.
        // Если найден более экономичный допустимый вариант, уточняем шаг.
        let mut seen: Option<[f64; 4]> = None;
        for _ in 0..18 {
            if hi <= lo {
                break;
            }
            let scale = if seen.is_none() { hi } else { (lo + hi) * 0.5 };
            let Some(rows) = candidate(scale) else { break };
            let cost = sum(&rows);
            if cost <= sum(base) + 1e-8 {
                lo = scale;
                seen = Some(start);
                continue;
            }
            if cost >= sum(&best.0) - 1e-8 {
                hi = scale;
                seen = Some(totals(&rows));
                continue;
            }
            if seen == Some(totals(&rows)) && (hi - lo) * sum(base) < 0.001 {
                break;
            }
            seen = Some(totals(&rows));
            if Self::above(base, &rows) {
                if let Some(v) = self.shell.feasible_trial(&self.sls, &rows) {
                    if self.accepts(&rows)?
                        && (!self.needs_angular_confirmation()
                            || self.angular_result(&rows)?.is_none())
                    {
                        best = (rows, v);
                        hi = scale;
                        continue;
                    }
                }
            }
            lo = scale;
        }
        // После общего увеличения ПС2 проверяем, нужны ли добавки
        // во всех четырёх группах. Нижняя граница — реальные ряды ПС1.
        let a = totals(&best.0);
        if !self.symmetric && (0..4).all(|j| a[j] > start[j] + 1e-8) {
            let mut order = [0, 1, 2, 3];
            order.sort_by(|&i, &j| (a[j] - start[j]).total_cmp(&(a[i] - start[i])));
            for i in order {
                let mut low = rows::units(start[i]);
                let mut high = rows::units(a[i]);
                for step in 0..16 {
                    if high <= low + 1 && step > 0 {
                        break;
                    }
                    let test = if step == 0 {
                        low
                    } else {
                        low + (high - low) / 2
                    };
                    let mut trial = totals(&best.0);
                    trial[i] = test as f64 / 100.;
                    if let Some(rows) = self
                        .make(trial)
                        .filter(|r| Self::above(base, r) && sum(r) < sum(&best.0) - 1e-8)
                    {
                        if let Some(v) = self.shell.feasible_trial(&self.sls, &rows) {
                            if self.accepts(&rows)?
                                && (!self.needs_angular_confirmation()
                                    || self.angular_result(&rows)?.is_none())
                            {
                                best = (rows, v);
                                high = test;
                                continue;
                            }
                        }
                    }
                    low = test;
                }
            }
        }
        Ok(best)
    }
    fn directed_service(&self, base: &RowLayout) -> Result<(RowLayout, Verification), String> {
        let (rows, v) = self.greedy_service(base)?;
        let added = totals(&rows)
            .into_iter()
            .zip(totals(base))
            .filter(|(after, before)| after - before > 1e-8)
            .count();
        // Revisit competing allocations only when several groups grew.
        if added < 2 {
            return Ok((rows, v));
        }
        let alternative = v
            .cracks
            .as_ref()
            .ok()
            .and_then(|c| c.critical)
            .and_then(|k| {
                self.shell
                    .face_topup(&self.sls, self.limits, self.background, base, &rows, k)
            });
        if let Some((p, report)) = alternative {
            if sum(&p) < sum(&rows) - 1e-8
                && Self::above(base, &p)
                && self.accepts(&p).unwrap_or(false)
                && (!matches!(self.method, DesignMethod::Angular | DesignMethod::Combined)
                    || matches!(self.angular_result(&p), Ok(None)))
            {
                return Ok((p, report));
            }
        }
        Ok((rows, v))
    }
    fn greedy_service(&self, base: &RowLayout) -> Result<(RowLayout, Verification), String> {
        let check = |rows: &RowLayout| self.shell.feasible_trial(&self.sls, rows);
        if let Some(report) = check(base) {
            return Ok((base.clone(), report));
        }
        let a = totals(base);
        let study = RowStudy {
            joint: true,
            strength_seed: Some(a),
            ..Default::default()
        };
        let candidate = self
            .shell
            .design_rows_refined(&self.sls, self.limits, self.background, study)
            .map(|r| r.rows)
            .or_else(|_| {
                self.shell
                    .wood_service_recovery(&self.sls, self.limits, self.background, a)
            });
        let current = match candidate {
            Ok(rows) if Self::above(base, &rows) => {
                if let Some(report) = check(&rows).filter(|_| self.accepts(&rows).unwrap_or(false))
                {
                    return Ok((rows, report));
                }
                totals(&rows)
            }
            _ => a,
        };
        // Сначала сохраняем быстрый пропорциональный поиск там, где он работает.
        let mut bounded = false;
        let (mut lo, mut hi) = (0., 0.002);
        let mut best = None;
        for _ in 0..28 {
            let next = current.map(|v| v + (hi * 100. * v).ceil() / 100.);
            let Some(rows) = self.make(next) else {
                bounded = true;
                if best.is_none() && (0..4).any(|i| rows::units(current[i]) >= self.group_cap(i)) {
                    break;
                }
                if hi - lo < 0.0001 {
                    break;
                }
                hi = (lo + hi) * 0.5;
                continue;
            };
            if let Some(report) = check(&rows)
                .filter(|_| Self::above(base, &rows) && self.accepts(&rows).unwrap_or(false))
            {
                best = Some((hi, (rows, report)));
            } else {
                lo = hi;
            }
            if let Some((b, _)) = &best {
                if b - lo < 0.0001 {
                    break;
                }
                hi = (lo + b) * 0.5;
            } else {
                hi *= 2.;
                if hi > 10. {
                    break;
                }
            }
        }
        if let Some((_, result)) = best {
            return Ok(result);
        }
        if bounded {
            if let Some(result) = self.bounded_topup(base) {
                return Ok(result);
            }
        }
        Err("Не удалось подтвердить прочность и раскрытие трещин в заданных пределах".into())
    }

    fn group_cap(&self, i: usize) -> u32 {
        let limit = self.limits[i].iter().map(|b| b.area_cm2).sum::<f64>();
        rows::units(limit.min(self.shell.settings.maximum_area(self.shell.thickness_mm)))
    }

    // Возвращаемся к подтверждённым физическим рядам по прочности.
    // При смене диаметра рост площади может увеличить раскрытие. Проверяем
    // также варианты, где часть свободных групп остаётся на фоне.
    fn bounded_topup(&self, base: &RowLayout) -> Option<(RowLayout, Verification)> {
        let floor = totals(base).map(rows::units);
        let cap: [u32; 4] = std::array::from_fn(|i| self.group_cap(i));
        // Максимум по углам может сменить направление раньше, чем будет
        // достигнут предел площади. Поэтому нужен и внутренний уровень.
        // До трёх значений на свободную группу, одно на исчерпанную.
        let mut seeds = vec![floor];
        for i in 0..4 {
            if cap[i] <= floor[i] {
                continue;
            }
            let len = seeds.len();
            let mid = floor[i] + (cap[i] - floor[i]) / 2;
            for value in [mid, cap[i]] {
                if value == floor[i] {
                    continue;
                }
                for j in 0..len {
                    let mut q = seeds[j];
                    q[i] = value;
                    seeds.push(q);
                }
            }
        }
        let check = |q: [u32; 4]| {
            let rows = self.make(q.map(|v| v as f64 / 100.))?;
            if !Self::above(base, &rows) {
                return None;
            }
            let report = self.shell.feasible_trial(&self.sls, &rows)?;
            if !self.accepts(&rows).ok()? {
                return None;
            }
            if matches!(self.method, DesignMethod::Angular | DesignMethod::Combined)
                && self.angular_result(&rows).ok()?.is_some()
            {
                return None;
            }
            Some((rows, report))
        };
        // Сначала проверяем наиболее экономичные варианты. Исходная
        // раскладка уже проверена в начале greedy_service.
        seeds.sort_by_key(|q| q.iter().map(|&v| u64::from(v)).sum::<u64>());
        let (start, mut best) = seeds
            .into_iter()
            .skip(1)
            .find_map(|q| check(q).map(|v| (q, v)))?;
        // При конкурирующих пиках результат зависит от порядка уточнения.
        let mut order = [0, 1, 2, 3];
        order.sort_by_key(|&i| std::cmp::Reverse(start[i] - floor[i]));
        let count = order.iter().take_while(|&&i| start[i] > floor[i]).count();
        for pass in 0..count.min(2) {
            if pass == 1 {
                order[..count].reverse();
            }
            let mut q = start;
            // Снимаем лишний добор по одной группе с шагом 0,01 см²/м.
            // Сохраняем только проверенную точку, не предполагаем допустимость
            // всей области между ней и предыдущим решением.
            for &i in &order[..count] {
                let mut probe = q;
                probe[i] = floor[i];
                if let Some(hit) = check(probe) {
                    q = probe;
                    if sum(&hit.0) < sum(&best.0) {
                        best = hit;
                    }
                    continue;
                }
                let mut lo = floor[i];
                while q[i] - lo > 1 {
                    probe[i] = lo + (q[i] - lo) / 2;
                    if let Some(hit) = check(probe) {
                        q = probe;
                        if sum(&hit.0) < sum(&best.0) {
                            best = hit;
                        }
                    } else {
                        lo = probe[i];
                    }
                }
            }
        }
        Some(best)
    }
    fn above(base: &RowLayout, rows: &RowLayout) -> bool {
        Shell::require_strength_rows(base, rows).is_ok()
    }
}

// Отражение относительно биссектрисы X,Y. Касательные компоненты не меняют знак.
pub(crate) fn exchange_loads(d: &mut Demand) {
    for f in [
        &mut d.design,
        &mut d.design_long,
        &mut d.normative,
        &mut d.normative_long,
    ] {
        f.n.swap(0, 1);
        f.m.swap(0, 1);
    }
}

fn exchange_direction(dir: &mut Option<Direction>) {
    if let Some(v) = dir {
        use std::f64::consts::{FRAC_PI_2, PI};
        v.angle_rad = (FRAC_PI_2 - v.angle_rad).rem_euclid(PI);
    }
}

// Дискретный поиск может найти несколько равноценных распределений. Фиксируем
// порядок по физическим данным до построения огибающих, включая этап прочности.
pub(crate) fn axis_order(
    limits: &RowLayout,
    bg: &[Option<Background>; 4],
    d: &[Demand],
) -> std::cmp::Ordering {
    use std::cmp::Ordering::Equal;
    for i in 0..2 {
        let (x, y) = (&limits[i], &limits[i + 2]);
        for (a, b) in x.iter().zip(y) {
            let cmp = a
                .cover_mm
                .total_cmp(&b.cover_mm)
                .then_with(|| a.area_cm2.total_cmp(&b.area_cm2))
                .then_with(|| a.diameter_mm.partial_cmp(&b.diameter_mm).unwrap_or(Equal));
            if cmp != Equal {
                return cmp;
            }
        }
        let key = |v: Option<Background>| v.map(|r| (r.area_cm2, r.diameter_mm));
        let cmp = x
            .len()
            .cmp(&y.len())
            .then_with(|| key(bg[i]).partial_cmp(&key(bg[i + 2])).unwrap_or(Equal));
        if cmp != Equal {
            return cmp;
        }
    }
    for case in d {
        for f in [
            case.design,
            case.design_long,
            case.normative,
            case.normative_long,
        ] {
            for v in [f.n, f.m] {
                if v[0] != v[1] {
                    return v[0].total_cmp(&v[1]);
                }
            }
        }
    }
    Equal
}

impl Shell {
    fn ordered_plan<T>(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        mut background: [Option<Background>; 4],
        method: DesignMethod,
        run: impl FnOnce(&Plan<'_>, bool) -> Result<T, String>,
    ) -> Result<T, String> {
        // У стены Y задана моделью устойчивости. Перестановка меняет задачу.

        let order = if self.wall.is_some() {
            std::cmp::Ordering::Less
        } else {
            axis_order(limits, &background, d)
        };
        if !order.is_gt() {
            let mut plan = self.make_plan(d, limits, background, method)?;
            plan.symmetric = order.is_eq();
            return run(&plan, false);
        }
        let mut shell = *self;
        let s = &mut shell.settings;
        std::mem::swap(&mut s.asbx, &mut s.asby);
        std::mem::swap(&mut s.astx, &mut s.asty);
        let mut limits = limits.clone();
        limits.rotate_left(2);
        background.rotate_left(2);
        let mut plan = shell.make_plan(d, &limits, background, method)?;
        for case in plan.uls.iter_mut().chain(&mut plan.sls) {
            exchange_loads(case);
        }
        run(&plan, true).map_err(|e| format!("Во внутренних осях X′ = Y, Y′ = X. {e}"))
    }

    fn solve_rows(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        method: DesignMethod,
        mut previous: Option<RowLayout>,
    ) -> Result<RowDesign, String> {
        self.ordered_plan(d, limits, background, method, |plan, flipped| {
            if let (true, Some(r)) = (flipped, &mut previous) {
                r.rotate_left(2);
            }
            let mut r = plan.finish(previous)?;
            if flipped {
                r.strength.rotate_left(2);
                r.rows.rotate_left(2);
                r.verification.areas.rotate_left(2);
                exchange_direction(&mut r.verification.strength_failure);
                if let Ok(c) = &mut r.verification.cracks {
                    exchange_direction(&mut c.critical);
                }
            }
            Ok(r)
        })
    }

    /// Select a strength algorithm. All methods use inclined SLS strips.
    /// Each row limit is in cm²/m. Only the last row may be unbounded.
    pub fn design_rows_with_method(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<RowDesign, String> {
        self.solve_rows(d, limits, background, method, None)
    }
    fn make_plan<'a>(
        &'a self,
        d: &[Demand],
        limits: &'a RowLayout,
        background: [Option<Background>; 4],
        method: DesignMethod,
    ) -> Result<Plan<'a>, String> {
        let mut model = *self;
        let s = &mut model.settings;
        [s.asbx, s.astx, s.asby, s.asty] =
            std::array::from_fn(|i| limits[i].first().map_or(0., |r| r.cover_mm));
        model.input(d)?;
        if d.iter().any(|v| {
            [v.design, v.design_long, v.normative, v.normative_long]
                .iter()
                .any(|f| f.n.iter().chain(&f.m).any(|x| !x.is_finite()))
        }) {
            return Err("Некорректные усилия".into());
        }
        self.require_concrete_shear(d)?;
        let mut uls = Vec::new();
        let mut sls = Vec::new();
        for &v in d {
            if nonzero(v.design) || nonzero(v.design_long) {
                uls.push(Demand {
                    normative: Forces::default(),
                    normative_long: Forces::default(),
                    ..v
                });
            }
            if nonzero(v.normative) || nonzero(v.normative_long) {
                sls.push(Demand {
                    design: Forces::default(),
                    design_long: Forces::default(),
                    ..v
                });
            }
        }
        let empty = Demand {
            id: d[0].id,
            design: Forces::default(),
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        };
        if uls.is_empty() {
            uls.push(empty);
        }
        if sls.is_empty() {
            sls.push(empty);
        }
        let plan = Plan {
            symmetric: false,
            shell: self,
            limits,
            background,
            method,
            uls,
            sls,
            tracker: std::cell::RefCell::new(rows::Tracker::new(self.early_angles(method))),
            wood: Default::default(),
        };
        Ok(plan)
    }
}
impl Plan<'_> {
    // Проверка до добора и после любого изменения рядов. На втором этапе
    // при изменении площади заново проверяем раскрытие и возвращаем новый отчёт.
    fn guard(
        &self,
        seed: RowLayout,
        service: Option<Verification>,
    ) -> Result<(RowLayout, Option<Verification>), String> {
        let mut witness = None;
        if self.accepts(&seed)? {
            witness = match self.angular_result(&seed)? {
                Some(dir) => Some(dir),
                None => self.shell.refined_strength_failure(&self.uls, &seed)?,
            };
            if witness.is_none() {
                return Ok((seed, service));
            }
        }
        self.supplement_strength(&seed, service.is_some(), witness)
            .ok_or_else(|| match self.method {
                DesignMethod::Angular => {
                    "Не найдена раскладка после итоговой проверки Капра–Мори".into()
                }
                _ => "Не найдена раскладка после итоговой проверки Вуда K и Капра–Мори".into(),
            })
    }

    fn supplement_strength(
        &self,
        seed: &RowLayout,
        service: bool,
        mut witness: Option<Direction>,
    ) -> Option<(RowLayout, Option<Verification>)> {
        let start = totals(seed).map(rows::units);
        let free: [u32; 4] = std::array::from_fn(|i| self.group_cap(i).saturating_sub(start[i]));
        let mut best: Option<(RowLayout, Option<Verification>)> = None;
        // Перебираем отдельные группы и совместный рост. Исчерпанные
        // группы остаются на пределе, включая дробный фон.
        for mask in [1u8, 2, 4, 8, 15] {
            let delta: [u32; 4] =
                std::array::from_fn(|i| if mask & (1 << i) != 0 { free[i] } else { 0 });
            // Предельная добавка к каждой группе за один поиск — 20,48 см²/м.
            let cap = delta.iter().copied().max()?.min(2048);
            if cap == 0 || (mask == 15 && delta.iter().filter(|v| **v > 0).count() < 2) {
                continue;
            }
            let make = |step: u32| {
                let q = std::array::from_fn(|i| (start[i] + step.min(delta[i])) as f64 / 100.);
                self.make(q)
            };
            let mut trial = |step: u32| {
                let r = make(step)?;
                if !Self::above(seed, &r) {
                    return None;
                }
                if let Some(dir) = witness {
                    if !self.shell.trial_direction(&self.uls, &r, dir).ok()? {
                        return None;
                    }
                }
                if !self.confirmed(&r) {
                    return None;
                }
                if let Some(dir) = self.shell.refined_strength_failure(&self.uls, &r).ok()? {
                    witness = Some(dir);
                    return None;
                }
                let report = if service {
                    Some(self.shell.feasible_trial(&self.sls, &r)?)
                } else {
                    None
                };
                Some((r, report))
            };
            let mut l = 0;
            let mut h = 1;
            loop {
                // После пробы l любой следующий шаг добавляет не меньше,
                // чем l+1. Сравниваем реальные площади, включая дробный фон.
                // Монотонность несущей способности здесь не требуется.
                if best
                    .as_ref()
                    .is_some_and(|b| make(l + 1).is_some_and(|r| sum(&r) >= sum(&b.0)))
                {
                    break;
                }
                if let Some(mut found) = trial(h) {
                    while h - l > 1 {
                        let mid = (h + l) / 2;
                        if let Some(q) = trial(mid) {
                            found = q;
                            h = mid;
                        } else {
                            l = mid;
                        }
                    }
                    if best.as_ref().is_none_or(|b| sum(&found.0) < sum(&b.0)) {
                        best = Some(found);
                    }
                    break;
                }
                if h == cap {
                    break;
                }
                l = h;
                h = (h * 2).min(cap);
            }
        }
        best
    }

    fn finish(&self, previous: Option<RowLayout>) -> Result<RowDesign, String> {
        let plan = self;
        let strength = match previous {
            Some(rows) if plan.needs_angular_confirmation() => plan.guard(rows, None)?.0,
            Some(rows) => rows,
            None => plan.strength()?,
        };
        let (rows, verification) = with_crack_cache(|| {
            let (rows, v) = plan.service(&strength)?;
            for q in plan.equal_candidates(&rows) {
                if Self::above(&strength, &q) && plan.confirmed(&q) {
                    if let Ok(report) = plan.shell.check_rows(&plan.sls, &q) {
                        if report.passed() {
                            return Ok::<_, String>((q, report));
                        }
                    }
                }
            }
            Ok((rows, v))
        })
        .0?;
        Shell::require_strength_rows(&strength, &rows)?;
        let (rows, mut verification) = if plan.needs_angular_confirmation() && rows != strength {
            let (r, report) = self.guard(rows, Some(verification))?;
            Shell::require_strength_rows(&strength, &r)?;
            (r, report.ok_or("Нет отчёта после итоговой проверки")?)
        } else {
            (rows, verification)
        };
        if !plan.needs_angular_confirmation() {
            if !plan.accepts(&rows)? {
                return Err("Итоговая проверка прочности не пройдена".into());
            }
            // Сохраняем собственный критерий Вуда, но не выдаём отчёт ПС2 за
            // подтверждение прочности на наклонной полосе.
            verification.strength_failure =
                self.shell.check_rows(&plan.uls, &rows)?.strength_failure;
            if let Some(x) = verification.strength_failure {
                return Err(format!(
                    "Вуд: не подтверждена наклонная полоса, сочетание {}, угол {:.4}°",
                    x.combination,
                    x.angle_rad.to_degrees()
                ));
            }
        }
        verification.wall_effects = rows::effects(self.shell, &plan.uls, &rows)?;
        verification.warnings = self.shell.load_warnings(&plan.uls, verification.areas);
        if !verification.passed() {
            return Err("Итоговая проверка трещин и площадей не пройдена".into());
        }
        Ok(RowDesign {
            strength,
            rows,
            verification,
        })
    }
}
impl Shell {
    pub(crate) fn single_rows(&self, a: [f64; 4]) -> RowLayout {
        let s = self.settings;
        std::array::from_fn(|i| {
            vec![BarRow {
                cover_mm: [s.asbx, s.astx, s.asby, s.asty][i],
                area_cm2: a[i],
                diameter_mm: None,
            }]
        })
    }

    /// One row per face and axis, using the covers in Settings.
    pub fn design_with_method(&self, d: &[Demand], method: DesignMethod) -> Result<Cell, String> {
        self.single_design(d, method, None)
    }
    pub(crate) fn stage_cell(
        &self,
        d: &[Demand],
        previous: Cell,
        stage: usize,
    ) -> Result<Cell, String> {
        let method = DesignMethod::default();
        if stage == 0 {
            let limits = self.single_rows([f64::INFINITY; 4]);
            let rows = self.ordered_plan(d, &limits, [None; 4], method, |plan, flipped| {
                let mut r = plan.strength()?;
                if flipped {
                    r.rotate_left(2);
                }
                Ok(r)
            })?;
            let a = totals(&rows);
            Ok(Cell {
                warnings: self.load_warnings(d, a),
                verified: true,
                areas: a,
                strength_areas: Some(a),
                ..previous
            })
        } else {
            self.single_design(d, method, Some(self.single_rows(previous.areas)))
        }
    }
    fn single_design(
        &self,
        d: &[Demand],
        method: DesignMethod,
        previous: Option<RowLayout>,
    ) -> Result<Cell, String> {
        let r = self.solve_rows(
            d,
            &self.single_rows([f64::INFINITY; 4]),
            [None; 4],
            method,
            previous,
        )?;
        let a = r.verification.areas;
        let c = r.verification.cracks?;
        let (governing_strength, governing_angle) = match method {
            DesignMethod::Combined | DesignMethod::Angular => {
                rows::governing(self, d, &r.strength)?
            }
            _ => (0, None),
        };
        Ok(Cell {
            warnings: r.verification.warnings,
            areas: a,
            strength_areas: Some(totals(&r.strength)),
            crack_short: c.crack_short,
            crack_long: c.crack_long,
            crack_ratio: c.crack_ratio,
            verified: true,
            service_verified: true,
            diagnostic: String::new(),
            governing_strength,
            governing_angle,
            governing_crack: c.critical.map_or(0, |v| v.combination),
        })
    }
}

#[cfg(test)]
mod repair_tests {
    use super::*;

    fn guard_case() -> Demand {
        Demand {
            id: 21,
            design: Forces {
                n: [0.; 3],
                m: [130., 0., 0.],
            },
            design_long: Forces::default(),
            normative: Forces {
                n: [0.; 3],
                m: [32., 0., 0.],
            },
            normative_long: Forces::default(),
        }
    }

    #[test]
    fn guard_recovers_on_a_second_physical_row() {
        let s = Shell::plate(300., Settings::default());
        let d = guard_case();
        let mut limits = s.single_rows([6.; 4]);
        limits[0].push(BarRow {
            cover_mm: 80.,
            area_cm2: 14.,
            diameter_mm: None,
        });
        let p = s
            .make_plan(&[d], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        let seed = p.make([6.; 4]).unwrap();
        assert!(s.refined_strength_failure(&p.uls, &seed).unwrap().is_some());
        let result = p.finish(Some(seed.clone())).unwrap();
        assert_eq!(result.strength[0][0], seed[0][0]);
        assert_eq!(result.strength[0][1].cover_mm, 80.);
        assert!(result.strength[0][1].area_cm2 > 0.);
        assert_eq!(&result.strength[1..], &seed[1..]);
        assert!(p.confirmed(&result.strength));
        assert!(s.check_rows(&[d], &result.rows).unwrap().passed());
        assert!(Plan::above(&result.strength, &result.rows));
    }

    #[test]
    fn guard_rechecks_service_and_never_uses_an_old_report() {
        let s = Shell::plate(300., Settings::default());
        let d = guard_case();
        let limits = s.single_rows([20., 6., 6., 6.]);
        let p = s
            .make_plan(&[d], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        let seed = p.make([6.; 4]).unwrap();
        let old = s.check_rows(&p.sls, &seed).unwrap();
        let (r, report) = p.guard(seed.clone(), Some(old)).unwrap();
        let report = report.unwrap();
        assert!(Plan::above(&seed, &r) && report.passed());
        assert_ne!(r, seed);
        assert_eq!(report.areas, totals(&r));
        let check = s.check_rows(&[d], &r).unwrap();
        assert!(check.passed());
        assert_eq!(
            check.cracks.unwrap().crack_short,
            report.cracks.unwrap().crack_short
        );
        let (same, _) = p.guard(r.clone(), None).unwrap();
        assert_eq!(r, same);
    }

    #[test]
    fn guard_refuses_exhausted_caps() {
        let s = Shell::plate(300., Settings::default());
        let limits = s.single_rows([6.; 4]);
        let p = s
            .make_plan(&[guard_case()], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        assert!(p.finish(Some(limits.clone())).is_err());
    }

    #[test]
    fn fractional_background_and_joint_rounding() {
        let b = 4. * std::f64::consts::PI;
        let shell = Shell::plate(
            1100.,
            Settings {
                concrete: 5,
                steel: 0,
                minimum_percent: 1256. / 11000.,
                asbx: 56.,
                astx: 72.,
                asby: 88.,
                asty: 44.,
                ..Default::default()
            },
        );
        let bg = [Some(Background {
            area_cm2: b,
            diameter_mm: 20.,
        }); 4];
        let mut limits = shell.single_rows([75.; 4]);
        for (i, g) in limits.iter_mut().enumerate() {
            g[0].diameter_mm = Some(if i % 2 == 0 { 32. } else { 28. });
        }
        let plan_for = |design| {
            shell
                .make_plan(
                    &[Demand {
                        id: 1,
                        design,
                        design_long: Forces::default(),
                        normative: Forces::default(),
                        normative_long: Forces::default(),
                    }],
                    &limits,
                    bg,
                    DesignMethod::Combined,
                )
                .unwrap()
        };
        let plan = plan_for(Forces {
            n: [-409.5404, 55.5795, 149.3504],
            m: [207.6852, 395.0805, -335.8778],
        });
        let mut first = plan.make([12.58, b, 12.58, b]).unwrap();
        assert!(plan.confirmed(&first));
        assert!(!plan.confirmed(&plan.make([b; 4]).unwrap()));
        plan.finish_rounding(&mut first);
        assert_eq!(totals(&first), [b, b, 12.59, b]);
        assert_eq!(first[0][0].diameter_mm, Some(20.));
        assert_eq!(first[2][0].diameter_mm, Some(32.));
        assert!(plan.confirmed(&first));

        let plan = plan_for(Forces {
            n: [358.1173, 1343.3443, -445.4837],
            m: [-58.7144, 384.2147, 103.0777],
        });
        let mut second = plan.make([b, 13.70, 28.01, b]).unwrap();
        assert!(!plan.confirmed(&plan.make([b, 13.69, 28.01, b]).unwrap()));
        plan.finish_rounding(&mut second);
        assert_eq!(totals(&second)[1], 13.70);
        assert!(totals(&second)[2] < 28.01);
        assert!(plan.confirmed(&second));
    }

    #[test]
    fn repair_keeps_three_groups_at_their_seed() {
        let shell = Shell::plate(300., Settings::default());
        let limits = shell.single_rows([f64::INFINITY; 4]);
        let d = Demand {
            id: 1,
            design: Forces {
                n: [0.; 3],
                m: [130., 0., 0.],
            },
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        };
        let plan = shell
            .make_plan(&[d], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        let mut best = shell.single_rows([20., 6., 6., 6.]);
        let seed = [6.; 4];
        assert!(shell
            .integer_strength_failure(&[d], &shell.single_rows(seed))
            .unwrap()
            .is_some());
        plan.repair_direction(seed, &mut best);
        assert_eq!(totals(&best)[1..], [6.; 3]);
        assert!(totals(&best)[0] > 6. && totals(&best)[0] < 20.);
        assert!(plan.accepts(&best).unwrap());
        assert!(shell
            .integer_strength_failure(&[d], &best)
            .unwrap()
            .is_none());
    }

    #[test]
    fn moving_oblique_peak_can_be_covered_on_one_face() {
        let shell = Shell::plate(
            300.,
            Settings {
                concrete: 5,
                steel: 0,
                minimum_percent: 0.1,
                diameter_mm: 28.,
                ..Default::default()
            },
        );
        let d = Demand {
            id: 1,
            design: Forces::default(),
            design_long: Forces::default(),
            normative: Forces {
                n: [1115.9, -165.9, -151.9],
                m: [-41.66, -146.06, -11.94],
            },
            normative_long: Forces {
                n: [1031.55, -153.67, -139.32],
                m: [-38.42, -134.65, -11.12],
            },
        };
        let row = |cover_mm, area_cm2, d| BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: Some(d),
        };
        let limits = std::array::from_fn(|i| {
            if i < 2 {
                vec![row(48., 20.106, 16.), row(98., f64::INFINITY, 28.)]
            } else {
                vec![row(70., f64::INFINITY, 28.)]
            }
        });
        let plan = shell
            .make_plan(&[d], &limits, [None; 4], DesignMethod::Combined)
            .unwrap();
        let base = plan.make([11.68, 22.30, 3., 18.67]).unwrap();
        let first = plan.make([34., 25., 6., 22.]).unwrap();
        let v = shell.check_rows(&[d], &base).unwrap();
        assert!(!v.passed());
        let k = shell
            .check_rows(&[d], &first)
            .unwrap()
            .cracks
            .unwrap()
            .critical
            .unwrap();
        let (p, v) = shell
            .face_topup(&[d], &limits, [None; 4], &base, &first, k)
            .unwrap();
        assert!(v.passed());
        assert_eq!(p[0], base[0]);
        assert_eq!(p[2], base[2]);
        assert!(Plan::above(&base, &p) && sum(&p) < sum(&first));
    }
}

#[test]
fn restart_rounding_preserves_decimal_ties() {
    for k in 0..20000 {
        let v = (k as f64 + 0.5) / 100.;
        for x in [v, v.next_up(), v.next_down()] {
            assert_eq!(round_area(x), format!("{x:.2}").parse::<f64>().unwrap());
        }
    }
}
