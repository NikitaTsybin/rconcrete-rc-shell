//! Один параметр площади на произвольное число физических рядов.
use super::{Face, Layer, OrientedSection};
use crate::{Combined, Demand, Group, Shell};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub struct AreaGroup {
    pub id: u32,
    pub layer_ids: Vec<u32>,
    pub min_cm2: f64,
    pub max_cm2: f64,
}

/// Граница площади относится к конкретной грани и направлению, без привязки
/// к числу переменных подбора. Одна переменная может входить несколько раз.
struct Band {
    rows: Vec<usize>,
    fixed: f64,
    weights: BTreeMap<usize, usize>,
}
impl Band {
    fn sum(&self, x: &[f64]) -> f64 {
        self.fixed
            + self
                .weights
                .iter()
                .map(|(&j, &w)| x[j] * w as f64)
                .sum::<f64>()
    }
}

struct SecondRow {
    index: usize,
    limit: f64,
    id: u32,
    cover: f64,
    diameter: f64,
}

pub struct GroupPlan {
    rows: Vec<Layer>,
    groups: Vec<AreaGroup>,
    index: Vec<Option<usize>>,
    bands: Vec<Band>,
    lower: f64,
    upper: f64,
    shell: Shell,
    second: Vec<SecondRow>,
}
#[derive(Debug)]
pub struct GroupDesign {
    pub layers: Vec<Layer>,
    /// Площадь каждого ряда группы, см²/м.
    pub areas: BTreeMap<u32, f64>,
    pub total_cm2: f64,
    pub trials: usize,
}

impl GroupPlan {
    pub fn new(shell: &Shell, input: &[Layer]) -> Result<Self, String> {
        let ready = Shell {
            second_order: true,
            ..*shell
        };
        let section = OrientedSection::new(&ready, input)?;
        let rows = section.layers;
        let upper = shell.settings.area_limit(shell.thickness_mm);
        let lower = shell.settings.minimum_percent * shell.thickness_mm / 10.;
        let mut map = BTreeMap::new();
        for row in &rows {
            let Some(id) = row.group else {
                if row.max_area_cm2.is_some() {
                    return Err(format!(
                        "Ряд {} без группы имеет фиксированную площадь",
                        row.id
                    ));
                }
                continue;
            };
            let cap = row.max_area_cm2.unwrap_or(upper);
            if !cap.is_finite() || cap <= 0. {
                return Err(format!("Предел площади ряда {} некорректен", row.id));
            }
            let g = map.entry(id).or_insert_with(|| AreaGroup {
                id,
                layer_ids: vec![],
                min_cm2: 0.,
                max_cm2: upper,
            });
            g.layer_ids.push(row.id);
            g.min_cm2 = g.min_cm2.max(row.area_cm2);
            g.max_cm2 = g.max_cm2.min(cap);
        }
        let mut groups: Vec<_> = map.into_values().collect();
        let mut dirs = BTreeMap::new();
        let mut index = vec![];
        for (i, row) in rows.iter().enumerate() {
            let j = row
                .group
                .map(|id| groups.binary_search_by_key(&id, |g| g.id).unwrap());
            index.push(j);
            let dir = dirs
                .entry((row.face == Face::PlusZ, row.angle_deg.to_bits()))
                .or_insert_with(|| Band {
                    rows: vec![],
                    fixed: 0.,
                    weights: BTreeMap::new(),
                });
            dir.rows.push(i);
            if let Some(k) = j {
                *dir.weights.entry(k).or_default() += 1;
            } else {
                dir.fixed += row.area_cm2;
            }
        }
        let bands: Vec<_> = dirs.into_values().collect();
        for d in &bands {
            if d.weights.len() == 1 {
                let (&j, &w) = d.weights.first_key_value().unwrap();
                groups[j].min_cm2 = groups[j].min_cm2.max((lower - d.fixed) / w as f64);
            }
        }
        let lo: Vec<_> = groups.iter().map(|g| g.min_cm2).collect();
        for d in &bands {
            let reserve = upper - d.sum(&lo);
            if reserve < -1e-10 || (d.weights.is_empty() && d.fixed + 1e-10 < lower) {
                return Err(format!(
                    "Проверьте процент армирования в направлении ряда {}",
                    rows[d.rows[0]].id
                ));
            }
            for (&j, &w) in &d.weights {
                groups[j].max_cm2 = groups[j].max_cm2.min(lo[j] + reserve.max(0.) / w as f64);
            }
        }
        for g in &groups {
            if g.min_cm2 > g.max_cm2 {
                return Err(format!(
                    "Группа {} имеет несовместимые пределы площади",
                    g.id
                ));
            }
        }
        let hi: Vec<_> = groups.iter().map(|g| g.max_cm2).collect();
        if bands.iter().any(|d| d.sum(&hi) + 1e-10 < lower) {
            return Err("Пределы рядов ниже минимального процента".into());
        }
        // Привязки старого формата не участвуют в расчёте фактических рядов.
        let mut shell = *shell;
        let h = shell.thickness_mm;
        let cover = |face, angle| {
            rows.iter()
                .filter(|r| r.face == face && r.angle_deg == angle)
                .map(|r| r.cover_mm)
                .reduce(f64::min)
                .unwrap_or(h / 4.)
        };
        let s = &mut shell.settings;
        s.asbx = cover(Face::MinusZ, 0.);
        s.astx = cover(Face::PlusZ, 0.);
        s.asby = cover(Face::MinusZ, 90.);
        s.asty = cover(Face::PlusZ, 90.);
        Ok(Self {
            rows,
            groups,
            index,
            bands,
            second: Vec::new(),
            lower,
            upper,
            shell,
        })
    }

    /// Порядок переменных во всех векторах соответствует возрастанию номера группы.
    pub fn groups(&self) -> &[AreaGroup] {
        &self.groups
    }
    /// При превышении limit_cm2 остаток переходит на второй ряд той же
    /// грани и направления. Пределы группы действуют на сумму двух рядов.
    /// Диаметр добора применяется при превышении фона исходного ряда.
    pub fn with_second_row(
        mut self,
        source_id: u32,
        limit_cm2: f64,
        id: u32,
        cover_mm: f64,
        diameter_mm: f64,
    ) -> Result<Self, String> {
        let index = self
            .rows
            .iter()
            .position(|r| r.id == source_id)
            .ok_or_else(|| format!("Не найден исходный ряд {source_id}"))?;
        let row = &self.rows[index];
        if row.group.is_none() || self.second.iter().any(|b| b.index == index) {
            return Err(format!("Для ряда {source_id} второй ряд недоступен"));
        }
        if self.rows.iter().any(|r| r.id == id) || self.second.iter().any(|b| b.id == id) {
            return Err(format!("Повторяется номер ряда {id}"));
        }
        if !(limit_cm2.is_finite()
            && limit_cm2 >= row.area_cm2
            && row.cover_mm < cover_mm
            && cover_mm < self.shell.thickness_mm / 2.
            && (6.0..=40.).contains(&diameter_mm))
        {
            return Err(format!("Проверьте предел и геометрию второго ряда {id}"));
        }
        self.second.push(SecondRow {
            index,
            limit: limit_cm2,
            id,
            cover: cover_mm,
            diameter: diameter_mm,
        });
        self.second.sort_by_key(|r| r.index);
        Ok(self)
    }
    pub fn layout(&self, x: &[f64]) -> Result<Vec<Layer>, String> {
        if self.groups.len() != x.len() {
            return Err("Неверное число площадей групп".into());
        }
        for (g, &a) in self.groups.iter().zip(x) {
            if !(g.min_cm2..=g.max_cm2).contains(&a) {
                return Err(format!("Площадь группы {} вне диапазона", g.id));
            }
        }
        for d in &self.bands {
            if !(self.lower - 1e-10..=self.upper + 1e-10).contains(&d.sum(x)) {
                return Err(format!(
                    "Нарушен процент армирования в направлении ряда {}",
                    self.rows[d.rows[0]].id
                ));
            }
        }
        let mut r = self.rows.clone();
        for (row, k) in r.iter_mut().zip(&self.index) {
            if let Some(j) = k {
                row.area_cm2 = x[*j];
            }
        }
        for b in &self.second {
            let first = &mut r[b.index];
            if first.area_cm2 > self.rows[b.index].area_cm2 {
                first.diameter_mm = b.diameter;
            }
            if first.area_cm2 > b.limit {
                let extra = Layer {
                    id: b.id,
                    cover_mm: b.cover,
                    area_cm2: first.area_cm2 - b.limit,
                    max_area_cm2: None,
                    ..*first
                };
                first.area_cm2 = b.limit;
                r.push(extra);
            }
        }
        Ok(r)
    }
    /// Суммируем столбцы физических рядов при фиксированных деформациях.
    pub fn derivatives(
        &self,
        x: &[f64],
        q: super::State,
        stage: super::Stage,
    ) -> Result<Vec<[f64; 6]>, String> {
        let section = OrientedSection::new(
            &Shell {
                second_order: true,
                ..self.shell
            },
            &self.layout(x)?,
        )?;
        let mut result = vec![[0.; 6]; x.len()];
        // После заполнения первого ряда меняется только добавочный.
        // В точке перехода используем производную слева.
        let mut active = self.index.clone();
        for b in &self.second {
            if let Some(j) = self.index[b.index] {
                if x[j] > b.limit {
                    active[b.index] = None;
                    active.push(Some(j));
                }
            }
        }
        for (var, col) in active.iter().zip(section.derivatives(q, stage).bars) {
            if let Some(j) = var {
                for (dest, v) in result[*j].iter_mut().zip(col) {
                    *dest += v;
                }
            }
        }
        Ok(result)
    }

    // Полный сдвиг относится только к бетону в осях, в которых
    // каждый стержень параллелен одной из двух координатных осей.
    fn check_shear_in_bar_axes(&self, d: &[Demand]) -> Result<(), String> {
        if self
            .rows
            .iter()
            .all(|r| r.angle_deg == 0. || r.angle_deg == 90.)
        {
            if let Some(e) = self.shell.concrete_shear_failure(d) {
                return Err(format!("Предел бетона при сдвиге. {e:?}"));
            }
            return Ok(());
        }
        let axis = self.rows[0].angle_deg;
        if !self.rows.iter().all(|r| {
            let delta = (r.angle_deg - axis).abs();
            delta == 0. || (delta - 90.).abs() < 1e-12
        }) {
            // Общих осей нет. Вклад каждого ряда в Nxy и Mxy
            // вычисляется в шести уравнениях равновесия.
            return Ok(());
        }
        let angle = axis.rem_euclid(90.);
        let (sin, cos) = (2. * angle).to_radians().sin_cos();
        let shear = |[x, y, xy]: [f64; 3]| cos * xy - sin * (0.5 * x - 0.5 * y);
        if let Some(e) = self.shell.concrete_shear_failure_by(d, shear) {
            return Err(format!(
                "Предел бетона при сдвиге в осях арматуры ({angle}°). {e:?}"
            ));
        }
        Ok(())
    }

    /// Проверка готовых площадей и подбор используют одинаковые уравнения.
    pub fn check_strength(&self, demands: &[Demand], x: &[f64]) -> Result<(), String> {
        let c = Cases::new(self, demands)?;
        c.check(self, x)
    }
    pub fn design_strength(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        let cases = Cases::new(self, demands)?;
        let mut trials = 0;
        // Первыми проверяем недавние отказы. Состав сочетаний не меняется.
        let mut first = 0;
        let mut memo = std::collections::HashMap::new();
        let mut test = |x: &[f64]| {
            trials += 1;
            let key = x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            if let Some(ok) = memo.get(&key) {
                return *ok;
            }
            let ok = cases.check_first(self, x, &mut first).is_ok();
            if memo.len() < 1024 {
                memo.insert(key, ok);
            }
            ok
        };
        let lo: Vec<_> = self.groups.iter().map(|g| g.min_cm2).collect();
        let mut best = lo.clone();
        if !test(&best) {
            if self.groups.is_empty() {
                cases.check(self, &best)?;
            }
            let mut found = false;
            // Увеличиваем все переменные. При общем пределе направления
            // учитываем, сколько физических рядов прибавит каждое изменение.
            for f in [0.025, 0.05, 0.1, 0.2, 0.4, 0.65, 0.85, 1.] {
                let x = self.grow(&lo, f);
                if test(&x) {
                    best = x;
                    found = true;
                    break;
                }
            }
            if !found {
                if let Some(start) = self.independent_start(&lo, &cases, &mut test) {
                    best = start;
                    found = true;
                }
            }
            if !found {
                let msg = cases
                    .check(self, &self.grow(&lo, 1.))
                    .err()
                    .unwrap_or_default();
                return Err(format!(
                    "Не найдена допустимая раскладка по группам. Последняя проба. {msg}"
                ));
            }
            self.refine(&mut best, &mut test);
        }
        cases.check(self, &best)?;
        let layers = self.layout(&best)?;
        let total_cm2 = layers.iter().map(|r| r.area_cm2).sum();
        Ok(GroupDesign {
            layers,
            total_cm2,
            areas: self
                .groups
                .iter()
                .zip(best)
                .map(|(g, a)| (g.id, a))
                .collect(),
            trials,
        })
    }

    // Отказ при синхронном увеличении всех групп не доказывает
    // исчерпания сечения. Упругий прогноз нужен только для выбора
    // следующего вектора. Каждый кандидат проверяем по реальным диаграммам.
    fn independent_start(
        &self,
        lo: &[f64],
        cases: &Cases,
        test: &mut impl FnMut(&[f64]) -> bool,
    ) -> Option<Vec<f64>> {
        if self.groups.len() < 2 {
            return None;
        }
        let mut a = lo.to_vec();
        for _ in 0..24 {
            let rows = self.layout(&a).ok()?;
            let sh = Shell {
                second_order: true,
                ..self.shell
            };
            let sec = OrientedSection::new(&sh, &rows).ok()?;
            let corrected;
            let states = if let Some(g) = &cases.wall {
                let iy = rows
                    .iter()
                    .filter(|r| r.angle_deg == 90.)
                    .map(|r| {
                        1e-4 * r.area_cm2 * ((sh.thickness_mm / 2. - r.cover_mm) / 1000.).powi(2)
                    })
                    .sum();
                corrected = crate::wall::fixed_rows(g, &cases.raw, iy).ok()?.0;
                &corrected
            } else {
                &cases.raw
            };
            let mut factor = vec![1_f64; lo.len()];
            for c in states {
                let rev = c.reverse.get(&0).copied().unwrap_or_default();
                for (k, load) in [Some(c.design[0]), Some(c.design_long[0]), rev[0], rev[1]]
                    .into_iter()
                    .enumerate()
                {
                    let Some(load) = load else { continue };
                    let mut goal = sec.core.target(load).ok()?;
                    if goal == [0.; 6] {
                        continue;
                    }
                    let core = if let Some(frame) = &sec.frame {
                        goal = frame.local(goal);
                        &frame.section
                    } else {
                        &sec.core
                    };
                    let stage = if k % 2 == 1 {
                        super::Stage::Sustained
                    } else {
                        super::Stage::Design
                    };
                    let m = core.material(stage);
                    let elastic = super::super::Material {
                        rs: 1e8,
                        rsc: 1e8,
                        ..m
                    };
                    let trial = core
                        .newton(goal, elastic, [-0.005, -0.005, 0., 0., 0., 0.])
                        .or_else(|| core.newton(goal, elastic, core.steel_seed(goal)));
                    let Some(v) = trial else { continue };
                    if v.passed() && core.newton(goal, m, v.q).is_some_and(|s| s.passed()) {
                        continue;
                    }
                    for (i, r) in rows.iter().enumerate() {
                        let Some(id) = r.group else { continue };
                        let j = self.groups.binary_search_by_key(&id, |g| g.id).ok()?;
                        let sigma = 200. * core.strain_at(i, v.q);
                        let ratio = (sigma / m.rs).max(-sigma / m.rsc);
                        if ratio > 1. {
                            factor[j] = factor[j].max((ratio * 1.012).clamp(1.025, 5.));
                        }
                    }
                }
            }
            let mut next: Vec<_> = a
                .iter()
                .enumerate()
                .map(|(i, x)| (x * factor[i]).min(self.groups[i].max_cm2))
                .collect();
            if next == a {
                next = a
                    .iter()
                    .enumerate()
                    .map(|(i, x)| (x * 1.12).min(self.groups[i].max_cm2))
                    .collect();
            }
            for b in &self.bands {
                let start = b.sum(&a);
                let stop = b.sum(&next);
                if stop > self.upper && stop > start {
                    let t = ((self.upper - start) / (stop - start)).clamp(0., 1.);
                    for &j in b.weights.keys() {
                        next[j] = a[j] + t * (next[j] - a[j]);
                    }
                }
            }
            if next == a {
                break;
            }
            if test(&next) {
                return Some(next);
            }
            a = next;
        }
        None
    }

    fn grow(&self, lo: &[f64], f: f64) -> Vec<f64> {
        let hi: Vec<_> = self.groups.iter().map(|g| g.max_cm2).collect();
        let mut steps = vec![f; lo.len()];
        for b in &self.bands {
            let start = b.sum(lo);
            let add = b.sum(&hi) - start;
            if add > 0. {
                let t = ((self.upper - start) / add).clamp(0., 1.);
                for &j in b.weights.keys() {
                    steps[j] = steps[j].min(t);
                }
            }
        }
        lo.iter()
            .enumerate()
            .map(|(i, &a)| {
                if steps[i] == 1. {
                    hi[i]
                } else {
                    (a + (hi[i] - a) * steps[i]).min(hi[i])
                }
            })
            .collect()
    }

    fn refine(&self, x: &mut Vec<f64>, test: &mut impl FnMut(&[f64]) -> bool) {
        // Каждый пробный вектор сразу раскрывается во все физические ряды.
        // Уточняем только до подтверждённой стороны границы ПС1.
        let reduce = |a: &mut Vec<f64>, test: &mut dyn FnMut(&[f64]) -> bool| {
            for (j, g) in self.groups.iter().enumerate() {
                let (mut l, mut r) = (g.min_cm2, a[j]);
                if l == r {
                    continue;
                }
                a[j] = l;
                if test(a) {
                    continue;
                }
                while r - l > 0.001 {
                    a[j] = (l + r) * 0.5;
                    if test(a) {
                        r = a[j];
                    } else {
                        l = a[j];
                    }
                }
                a[j] = r;
            }
        };
        reduce(x, test);
        // Переход между группами с разным числом рядов. Проверяем кандидата
        // только если физическая сумма площадей при обмене уменьшается.
        for fraction in [0.5, 0.2, 0.08, 0.03, 0.01, 0.003] {
            let mut changed = false;
            for (i, gi) in self.groups.iter().enumerate() {
                let drop = (x[i] - gi.min_cm2) * fraction;
                if drop < 0.001 {
                    continue;
                }
                for (j, gj) in self.groups.iter().enumerate() {
                    if i == j || x[j] >= gj.max_cm2 {
                        continue;
                    }
                    let mut a = x.clone();
                    a[i] -= drop;
                    a[j] = (a[j]
                        + 0.98 * drop * gi.layer_ids.len() as f64 / gj.layer_ids.len() as f64)
                        .min(gj.max_cm2);
                    if test(&a) {
                        *x = a;
                        changed = true;
                        break;
                    }
                }
            }
            if changed {
                reduce(x, test)
            }
        }
        reduce(x, test);
    }
}

struct Cases {
    raw: Vec<Combined>,
    wall: Option<Group>,
}
impl Cases {
    fn new(plan: &GroupPlan, d: &[Demand]) -> Result<Self, String> {
        let s = &plan.shell;
        let input = s.input(d)?;
        let raw = crate::combinations(&input)?;
        plan.check_shear_in_bar_axes(d)?;
        for c in &raw {
            if let Some(e) = c.wall_errors.get(&0) {
                return Err(format!("Сочетание {}. {e}", c.id));
            }
        }
        let wall = if s.wall.is_some() && !s.second_order {
            if plan
                .rows
                .iter()
                .any(|r| r.angle_deg != 0. && r.angle_deg != 90.)
            {
                return Err(
                    "Для наклонных рядов стены передайте усилия с учётом второго порядка".into(),
                );
            }
            Some(input.groups[0].clone())
        } else {
            None
        };
        Ok(Self { raw, wall })
    }
    fn check(&self, plan: &GroupPlan, x: &[f64]) -> Result<(), String> {
        self.check_first(plan, x, &mut 0)
    }
    fn check_first(&self, plan: &GroupPlan, x: &[f64], first: &mut usize) -> Result<(), String> {
        let rows = plan.layout(x)?;
        let shell = Shell {
            second_order: true,
            ..plan.shell
        };
        let section = OrientedSection::new(&shell, &rows)?;
        let corrected;
        let cases = if let Some(g) = &self.wall {
            let iy = rows
                .iter()
                .filter(|r| r.angle_deg == 90.)
                .map(|r| {
                    1e-4 * r.area_cm2 * ((shell.thickness_mm / 2. - r.cover_mm) / 1000.).powi(2)
                })
                .sum();
            corrected = crate::wall::fixed_rows(g, &self.raw, iy)?.0;
            &corrected
        } else {
            &self.raw
        };
        let start = (*first).min(cases.len().saturating_sub(1));
        for idx in (start..cases.len()).chain(0..start) {
            let c = &cases[idx];
            let rev = c.reverse.get(&0).copied().unwrap_or_default();
            for (k, f) in [Some(c.design[0]), Some(c.design_long[0]), rev[0], rev[1]]
                .into_iter()
                .enumerate()
            {
                let Some(load) = f else { continue };
                if load.n == [0.; 3] && load.m == [0.; 3] {
                    continue;
                }
                let sol = section.strength(load, k % 2 == 1).map_err(|e| {
                    *first = idx;
                    format!("Сочетание {}. {e}", c.id)
                })?;
                if !sol.passed() {
                    *first = idx;
                    return Err(format!("Сочетание {}. Превышены деформации", c.id));
                }
            }
        }
        Ok(())
    }
}
