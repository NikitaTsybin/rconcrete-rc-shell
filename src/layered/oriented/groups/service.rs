//! ПС2 для фиксированных и связанных групп произвольных направлений.
use super::super::Face;
use super::{Cases, Demand, GroupDesign, GroupPlan, OrientedSection, Shell};

#[derive(Clone, Debug, Default)]
pub struct ServiceCheck {
    /// При отказе исходной НДМ ширины и углы отсутствуют. Успех требует полного нового расчёта.
    pub error: Option<String>,
    pub long_mm: f64,
    pub short_mm: f64,
    pub pairs: [u64; 2],
    pub angles: [f64; 2],
    pub faces: [Option<Face>; 2],
    pub utilization: f64,
    pub unsupported: bool,
    /// На одной или нескольких нормалях без растянутой проекции принято ls = 400 мм.
    pub used_400: bool,
    pub overstress: bool,
}
impl ServiceCheck {
    pub fn passed(&self) -> bool {
        self.error.is_none()
            && !self.unsupported
            && !self.overstress
            && self.utilization <= 1. + 1e-8
    }
}

#[derive(Clone, Debug)]
pub struct GroupService {
    pub areas: Vec<f64>,
    pub initial: ServiceCheck,
    pub verified: ServiceCheck,
    pub attempts: usize,
    pub reserve: bool,
}

pub(super) struct Envelope<'a> {
    pub(super) plan: &'a GroupPlan,
    pub(super) cases: &'a Cases,
    pub(super) first: usize,
    pub(super) attempts: usize,
    pub(super) rejected: Option<String>,
    pub(super) seeds: Vec<crate::layered::service::Pair>,
}

impl Envelope<'_> {
    pub(super) fn evaluate(
        &mut self,
        x: &[f64],
        divisions: usize,
        early: bool,
    ) -> Result<ServiceCheck, String> {
        self.evaluate_inner(x, divisions, early, false)
    }
    fn evaluate_inner(
        &mut self,
        x: &[f64],
        divisions: usize,
        early: bool,
        predicate: bool,
    ) -> Result<ServiceCheck, String> {
        pr::bump(pr::SlsLayout);
        let _slslayout = pr::span(pr::SlsLayoutNs);
        if early {
            pr::bump(pr::Early);
        }
        if divisions >= 1800 {
            pr::bump(pr::Fine);
        }
        self.attempts += 1;
        let p = self.plan;
        let section = OrientedSection::new(
            &Shell {
                second_order: true,
                ..p.shell
            },
            &p.analysis_rows(x)?,
        )?;
        let mut r = ServiceCheck::default();
        let data = &self.cases.raw;
        let cache = pr::start_mode() != pr::ServiceStart::Cold;
        if cache && self.seeds.is_empty() {
            self.seeds.resize(data.len(), [None; 2]);
        }
        let start = if early { self.first } else { 0 };
        for j in (start..data.len()).chain(0..start) {
            let c = &data[j];
            let f = c.norm[0];
            let l = c.long[0];
            if [f.n, f.m, l.n, l.m] == [[0.; 3]; 4] {
                continue;
            }
            // Warm starts only for yes/no probes. All growth, initial,
            // final and public checks always use the reference solver.
            let previous = if cache && predicate {
                self.seeds[j]
            } else {
                [None; 2]
            };
            let warm = previous.iter().any(Option::is_some);
            let (rows, s) = section
                .normal_seeded(f, l, previous)
                .or_else(|e| {
                    if warm {
                        section.normal_search(f, l)
                    } else {
                        Err(e)
                    }
                })
                .map_err(|e| {
                    self.first = j;
                    format!("ПС2, сочетание {}. {e}", c.id)
                })?;
            if cache {
                self.seeds[j] = rows.seeds();
            }
            let mut a = if predicate && s.compact(divisions) {
                let Some(a) = s.screen(divisions, p.spacing_400) else {
                    self.first = j;
                    // Private predicate only. No incomplete report escapes.
                    return Err(String::new());
                };
                a
            } else if p.spacing_400 {
                s.search_with_spacing_400(divisions)?
            } else {
                s.search(divisions)?
            };
            if warm && (a.unsupported || a.overstress || (a.utilization - 1.).abs() < 1e-6) {
                pr::bump(pr::SlsBorder);
                let (rows, cold) = section.normal_search(f, l)?;
                self.seeds[j] = rows.seeds();
                a = if p.spacing_400 {
                    cold.search_with_spacing_400(divisions)?
                } else {
                    cold.search(divisions)?
                };
            }
            r.used_400 |= a.used_400;
            if a.long.long_mm > r.long_mm {
                r.long_mm = a.long.long_mm;
                r.angles[0] = (a.long.angle_deg + p.basis).rem_euclid(180.);
                r.faces[0] = Some(a.long.face);
                r.pairs[0] = c.id;
            }
            if a.short.short_mm > r.short_mm {
                r.short_mm = a.short.short_mm;
                r.angles[1] = (a.short.angle_deg + p.basis).rem_euclid(180.);
                r.faces[1] = Some(a.short.face);
                r.pairs[1] = c.id;
            }
            if a.utilization > r.utilization {
                self.first = j;
                r.utilization = a.utilization;
            }
            r.unsupported |= a.unsupported;
            r.overstress |= a.overstress;
            if early && !a.passed() {
                self.first = j;
                break;
            }
        }
        Ok(r)
    }
    pub(super) fn acceptable(&mut self, x: &[f64]) -> bool {
        self.evaluate_inner(x, 180, true, true)
            .is_ok_and(|v| v.passed())
    }
    fn finish(
        &mut self,
        lo: &[f64],
        mut x: Vec<f64>,
        initial: &ServiceCheck,
        reserve: bool,
    ) -> Result<GroupService, String> {
        let coarse = x.clone();
        let mut left = 0.;
        let mut right = 1.;
        for _ in 0..8 {
            let m = (left + right) * 0.5;
            let y = lo
                .iter()
                .zip(&coarse)
                .map(|(&l, &h)| l + m * (h - l))
                .collect::<Vec<_>>();
            if self.acceptable(&y) {
                right = m;
                x = y;
            } else {
                left = m;
            }
        }
        // Попытка убрать лишние приращения. Подбор по прочности служит нижней границей.
        let mut order = (0..x.len())
            .filter(|&j| x[j] > lo[j] + 0.001)
            .collect::<Vec<_>>();
        order.sort_by(|&a, &b| (x[b] - lo[b]).total_cmp(&(x[a] - lo[a])));
        if order.len() > 1 {
            for j in order {
                let high = x[j];
                x[j] = lo[j];
                if self.acceptable(&x) {
                    continue;
                }
                let mut low = lo[j];
                let mut ok = high;
                for _ in 0..5 {
                    if ok - low < 0.005 {
                        break;
                    }
                    x[j] = (low + ok) * 0.5;
                    if self.acceptable(&x) {
                        ok = x[j]
                    } else {
                        low = x[j]
                    }
                }
                x[j] = ok;
            }
        }
        let mut last = String::new();
        for candidate in [x, coarse] {
            let verified = match self.evaluate(&candidate, 1800, false) {
                Ok(v) => v,
                Err(e) => {
                    last = e;
                    continue;
                }
            };
            if !verified.passed() {
                last = format!("ПС2, контроль 0,1°: {verified:?}");
                continue;
            }
            if let Err(e) = self.cases.check(self.plan, &candidate) {
                self.rejected.get_or_insert_with(|| {
                    format!(
                        "Первый вариант, прошедший ПС2 ({:.5}/{:.5} мм), отклонён по ПС1. {e}",
                        verified.long_mm, verified.short_mm
                    )
                });
                last = e;
                continue;
            }
            return Ok(GroupService {
                areas: candidate,
                initial: initial.clone(),
                verified,
                attempts: self.attempts,
                reserve,
            });
        }
        Err(last)
    }
}

impl GroupPlan {
    /// По умолчанию при нулевой растянутой проекции
    /// используем ls=400 мм и сохраняем контроль ширины, напряжений и равновесия.
    pub fn with_spacing_400(mut self) -> Self {
        self.spacing_400 = true;
        self
    }

    /// Требовать ненулевую проекцию растянутых стержней вместо ls = 400 мм.
    pub fn require_tension_projection(mut self) -> Self {
        self.spacing_400 = false;
        self
    }

    pub fn check_service_all(&self, d: &[Demand], x: &[f64]) -> Result<ServiceCheck, String> {
        let cases = Cases::new(self, d)?;
        Envelope {
            plan: self,
            cases: &cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        }
        .evaluate(x, 1800, false)
    }
    /// Внешняя точка входа для произвольных рядов. Проверяем переданный фон ПС1.
    pub fn add_service(&self, d: &[Demand], x: &[f64]) -> Result<GroupService, String> {
        let cases = Cases::new(self, d)?;
        cases.check(self, x)?;
        self.add_verified(&cases, x)
    }
    pub fn design_service(&self, d: &[Demand]) -> Result<(GroupDesign, GroupService), String> {
        let strong = self.design_strength(d)?;
        let x = strong.areas.values().copied().collect::<Vec<_>>();
        Ok((strong, self.faces_inner(d, &x, true)?))
    }
    /// Полный путь эксперимента. Результат исходного добора сохраняется,
    /// если резервное уточнение не дало более дешёвого проверенного варианта.
    pub fn add_service_refined(&self, d: &[Demand], x: &[f64]) -> Result<GroupService, String> {
        self.refined_inner(d, x, false)
    }

    // Only design_service may pass the just-verified result of design_strength.
    pub(super) fn refined_inner(
        &self,
        d: &[Demand],
        x: &[f64],
        confirmed: bool,
    ) -> Result<GroupService, String> {
        let first = if confirmed {
            Cases::new(self, d).and_then(|cases| self.add_verified(&cases, x))
        } else {
            self.add_service(d, x)
        };
        let sum = |a: &[f64]| {
            self.groups
                .iter()
                .zip(a)
                .map(|(g, q)| q * g.layer_ids.len() as f64)
                .sum::<f64>()
        };
        if let Ok(ref v) = first {
            if !v.reserve && !v.initial.unsupported && sum(&v.areas) <= 2.5 * sum(x) {
                return first;
            }
        }
        let upper = first.as_ref().ok().map(|v| v.areas.as_slice());
        self.refine_service(d, x, upper).or(first)
    }
    fn add_verified(&self, cases: &Cases, lo: &[f64]) -> Result<GroupService, String> {
        self.grow_service(cases, lo, false)
    }

    /// Экспериментальная совместная оптимизация. При неудаче остаётся
    /// прежний проверяемый добор, включая резерв для трудных случаев.
    pub fn add_service_active(&self, d: &[Demand], lo: &[f64]) -> Result<GroupService, String> {
        let cases = Cases::new(self, d)?;
        cases.check(self, lo)?;
        let first = self.grow_service(&cases, lo, true);
        if first
            .as_ref()
            .is_ok_and(|v| !v.reserve && !v.initial.unsupported)
        {
            return first;
        }
        let upper = first.as_ref().ok().map(|v| v.areas.as_slice());
        self.refine_service(d, lo, upper).or(first)
    }

    fn grow_service(
        &self,
        cases: &Cases,
        lo: &[f64],
        active: bool,
    ) -> Result<GroupService, String> {
        let mut sweep = Envelope {
            plan: self,
            cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        };
        let initial = sweep.evaluate(lo, 1800, false)?;
        if initial.passed() {
            return Ok(GroupService {
                areas: lo.to_vec(),
                verified: initial.clone(),
                initial,
                attempts: 1,
                reserve: false,
            });
        }
        let mut x = lo.to_vec();
        let mut report = initial.clone();
        let mut last = String::new();
        // Группы, пересекающие критическую трещину на определяющей грани.
        for _ in 0..9 {
            let idx = usize::from(
                report.short_mm / self.shell.settings.acrcsh
                    > report.long_mm / self.shell.settings.acrcl,
            );
            let mut weight = vec![0_f64; lo.len()];
            let mut projected = 0.;
            for (r, group) in self.rows.iter().zip(&self.index) {
                if Some(r.face) != report.faces[idx] {
                    continue;
                }
                let c = (r.angle_deg - report.angles[idx])
                    .to_radians()
                    .cos()
                    .powi(2);
                projected += c * group.map_or(r.area_cm2, |j| x[j]);
                if let Some(j) = group {
                    weight[*j] += c;
                }
            }
            let mut scale = 0.;
            for (j, w) in weight.iter_mut().enumerate() {
                if x[j] >= self.groups[j].max_cm2 - 1e-10 {
                    *w = 0.;
                }
                scale += *w * *w / self.groups[j].layer_ids.len() as f64;
            }
            if scale < 1e-10 {
                break;
            }
            let step = projected.max(1.) * ((report.utilization - 1.) * 1.35).clamp(0.06, 1.);
            let mut y = x.clone();
            for (j, w) in weight.into_iter().enumerate() {
                y[j] = (x[j] + step * w / (scale * self.groups[j].layer_ids.len() as f64))
                    .min(self.groups[j].max_cm2);
            }
            if x == y || self.layout(&y).is_err() {
                break;
            }
            x = y;
            match sweep.evaluate(&x, 180, true) {
                Ok(r) if r.passed() => {
                    if active {
                        if let Some(ok) = self.active_sls(&mut sweep, lo, &x, &initial) {
                            return Ok(ok);
                        }
                    }
                    match sweep.finish(lo, x.clone(), &initial, false) {
                        Ok(v) => return Ok(v),
                        Err(e) => {
                            last = e;
                            break;
                        }
                    }
                }
                Ok(r) => report = r,
                Err(e) => {
                    last = e;
                    break;
                }
            }
        }
        for f in [0.005, 0.015, 0.04, 0.09, 0.18, 0.35, 0.6, 1.] {
            let z = self.grow(lo, f);
            if z == lo || !sweep.acceptable(&z) {
                continue;
            }
            match sweep.finish(lo, z, &initial, true) {
                Ok(v) => return Ok(v),
                Err(e) => last = e,
            }
        }
        let last = sweep.rejected.unwrap_or(last);
        Err(format!(
            "Добор ПС2 не подтверждён. Исходная проверка {initial:?}. {last}"
        ))
    }
}

// Только резервный поиск. Тот же критерий, что при основном доборе.
impl GroupPlan {
    pub fn refine_service(
        &self,
        d: &[Demand],
        lo: &[f64],
        upper: Option<&[f64]>,
    ) -> Result<GroupService, String> {
        let cases = Cases::new(self, d)?;
        cases.check(self, lo)?;
        let mut sweep = Envelope {
            plan: self,
            cases: &cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        };
        let initial = match sweep.evaluate(lo, 1800, false) {
            Ok(v) => v,
            Err(e) => ServiceCheck {
                error: Some(e),
                ..Default::default()
            },
        };
        if initial.passed() {
            return self.add_verified(&cases, lo);
        }
        let n = lo.len();
        let cost = |a: &[f64]| -> f64 {
            a.iter()
                .zip(lo)
                .zip(&self.groups)
                .map(|((v, l), g)| (v - l) * g.layer_ids.len() as f64)
                .sum()
        };
        let mut ceiling = f64::INFINITY;
        if let Some(x) = upper {
            if x.len() != n || x.iter().zip(lo).any(|(v, l)| v < l) {
                return Err("Нарушена нижняя граница ПС1".into());
            }
            cases.check(self, x)?;
            if sweep.evaluate(x, 1800, false)?.passed() {
                ceiling = cost(x);
            }
        }
        let mut best = None;
        let mut dirs = Vec::new();
        // Площади отдельных групп, пар, всех рядов одной грани и их дополнений.
        for j in 0..n {
            dirs.push(vec![j]);
            if n <= 8 {
                for k in j + 1..n {
                    dirs.push(vec![j, k]);
                }
            }
            if n >= 3 {
                dirs.push((0..n).filter(|&k| k != j).collect());
            }
        }
        for face in [Face::MinusZ, Face::PlusZ] {
            let mut ids = Vec::new();
            for (r, idx) in self.rows.iter().zip(&self.index) {
                if r.face == face {
                    if let Some(j) = idx {
                        ids.push(*j);
                    }
                }
            }
            ids.sort_unstable();
            ids.dedup();
            if !ids.is_empty() {
                dirs.push(ids);
            }
        }
        dirs.push((0..n).collect());
        dirs.sort_by_key(|v| (v.len(), v.clone()));
        dirs.dedup();
        let mass: f64 = self
            .groups
            .iter()
            .zip(lo)
            .map(|(g, q)| q * g.layer_ids.len() as f64)
            .sum();
        let mut step = (mass * 0.015).max(0.1);
        let mut active = vec![true; dirs.len()];
        for _ in 0..19 {
            if !active.iter().any(|a| *a) {
                break;
            }
            for (keep, dir) in active.iter_mut().zip(&dirs) {
                if !*keep {
                    continue;
                }
                let mut y = lo.to_vec();
                let mut room = false;
                for &j in dir {
                    let g = &self.groups[j];
                    let delta = step / (dir.len() * g.layer_ids.len()) as f64;
                    y[j] = (lo[j] + delta).min(g.max_cm2);
                    room |= y[j] < g.max_cm2;
                }
                *keep = room;
                if cost(&y) >= ceiling - 1e-8 || self.layout(&y).is_err() {
                    *keep = false;
                    continue;
                }
                if y == lo || !sweep.acceptable(&y) {
                    continue;
                }
                if let Ok(v) = sweep.finish(lo, y, &initial, true) {
                    *keep = false;
                    let c = cost(&v.areas);
                    if c < ceiling - 1e-8 {
                        ceiling = c;
                        best = Some(v);
                    }
                }
            }
            step *= 1.65;
        }
        let mut v = best.ok_or("Подтверждённое улучшение не найдено")?;
        v.attempts = sweep.attempts;
        Ok(v)
    }
}

/// Проверенный вариант из явно заданного перечня дополнительных физических рядов.
#[derive(Debug)]
pub struct Supplement {
    pub index: Option<usize>,
    pub layers: Vec<super::Layer>,
    pub added_cm2: f64,
    pub verified: ServiceCheck,
}

impl GroupPlan {
    /// Отдельный резерв после неудачи обычного добора. Каждый вариант содержит
    /// только новые фиксированные ряды. Старые ряды, включая вторые, заморожены.
    /// Возвращается минимальная добавка среди прошедших вариантов списка.
    pub fn service_supplements(
        &self,
        d: &[Demand],
        x: &[f64],
        options: &[Vec<super::Layer>],
    ) -> Result<Supplement, String> {
        self.check_strength(d, x)?;
        let mut base = self.layout(x)?;
        for r in &mut base {
            r.group = None;
            r.max_area_cm2 = None;
        }
        if let Ok(verified) = self.check_service_all(d, x) {
            if verified.passed() {
                return Ok(Supplement {
                    index: None,
                    layers: base,
                    added_cm2: 0.,
                    verified,
                });
            }
        }
        let mut costs = Vec::new();
        for (i, rows) in options.iter().enumerate() {
            if rows.is_empty()
                || rows.iter().any(|r| {
                    r.group.is_some()
                        || r.max_area_cm2.is_some()
                        || !r.area_cm2.is_finite()
                        || r.area_cm2 <= 0.
                })
            {
                return Err(format!("Вариант {}. Укажите дополнительные фиксированные ряды с положительной площадью",i+1));
            }
            costs.push((i, rows.iter().map(|r| r.area_cm2).sum::<f64>()));
        }
        costs.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut errors = Vec::new();
        for (i, added_cm2) in costs {
            let mut layers = base.clone();
            layers.extend_from_slice(&options[i]);
            // Новые направления могут изменить применимость предела Nxy/Mxy.
            // Перестраиваем сочетания и повторно проверяем обе группы ПС.
            let check = || -> Result<ServiceCheck, String> {
                let mut plan =
                    GroupPlan::new_with_vertical(&self.shell, &layers, self.basis + 90.)?;
                plan.spacing_400 = self.spacing_400;
                plan.projected_wall_stiffness = self.projected_wall_stiffness;
                let cases = Cases::new(&plan, d)?;
                cases.check(&plan, &[])?;
                let verified = Envelope {
                    plan: &plan,
                    cases: &cases,
                    first: 0,
                    attempts: 0,
                    rejected: None,
                    seeds: Vec::new(),
                }
                .evaluate(&[], 1800, false)?;
                if !verified.passed() {
                    return Err(format!(
                        "ПС2, раскрытие {:.5}/{:.5} мм, перегрузка стали {}, нет проекции {}",
                        verified.long_mm,
                        verified.short_mm,
                        verified.overstress,
                        verified.unsupported
                    ));
                }
                Ok(verified)
            };
            match check() {
                Ok(verified) => {
                    return Ok(Supplement {
                        index: Some(i),
                        layers,
                        added_cm2,
                        verified,
                    })
                }
                Err(e) => errors.push(format!("Вариант {}. {e}", i + 1)),
            }
        }
        Err(format!(
            "Среди {} вариантов дополнительных рядов нет подтверждённого. {}",
            options.len(),
            errors.join(" ")
        ))
    }
}

use crate::layered::profile as pr;
