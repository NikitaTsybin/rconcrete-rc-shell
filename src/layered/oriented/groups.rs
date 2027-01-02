//! Один параметр площади на произвольное число физических рядов.
mod joint;
mod service;
mod sls_faces;
mod sls_joint;
mod support;
use super::Seed;
use std::rc::Rc;

#[derive(Clone, Copy)]
pub(super) enum Transport {
    Cold,
    Warm,
    Analytic,
    Deferred,
    Joint,
    JointJacobian,
    StableJoint,
}
impl Transport {
    pub(super) fn deferred(self) -> bool {
        matches!(
            self,
            Self::Deferred | Self::Joint | Self::JointJacobian | Self::StableJoint
        )
    }
}
struct Bank {
    analytic: bool,
    rows: Vec<[Option<Seed>; 4]>,
}

pub use service::{GroupService, ServiceCheck, Supplement};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Start {
    Proportional,
    Both,
    Independent,
}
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

#[derive(Clone)]
struct SecondRow {
    index: usize,
    limit: f64,
    id: u32,
    cover: f64,
    diameter: f64,
}

pub struct GroupPlan {
    // Angle of the analysis X axis in the supplied coordinate system.
    basis: f64,
    spacing_400: bool,
    projected_wall_stiffness: bool,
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
        Self::new_with_vertical(shell, input, 90.)
    }
    /// Physical upward direction in the input axes, measured in degrees from X.
    /// A plate uses a stable material reference (the lowest physical row ID).
    pub fn new_with_vertical(
        shell: &Shell,
        input: &[Layer],
        vertical_deg: f64,
    ) -> Result<Self, String> {
        let vertical = super::angle(vertical_deg)?;
        let ready = Shell {
            second_order: true,
            ..*shell
        };
        let section = OrientedSection::new(&ready, input)?;
        let rows = section.layers;
        let basis = if shell.wall.is_some() {
            vertical - 90.
        } else {
            rows.iter().min_by_key(|r| r.id).unwrap().angle_deg
        };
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
                .filter(|r| r.face == face && relative(r.angle_deg, basis) == angle)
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
            basis,
            spacing_400: true,
            projected_wall_stiffness: false,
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

    /// Experimental steel contribution to second-order wall stiffness for
    /// physically inclined bars, assuming pure vertical bending. Not required
    /// for a change of input axes or for already amplified forces.
    pub fn with_projected_wall_stiffness(mut self) -> Self {
        self.projected_wall_stiffness = true;
        self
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
    fn active_rows(&self, x: &[f64]) -> Vec<Option<usize>> {
        let mut active = self.index.clone();
        for b in &self.second {
            if let Some(j) = self.index[b.index] {
                if x[j] > b.limit {
                    active[b.index] = None;
                    active.push(Some(j));
                }
            }
        }
        active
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
    /// ПС2 при заданных площадях групп после раскладки по физическим рядам.
    /// Для стены передаются усилия с уже учтённым вторым порядком.
    pub fn check_service(
        &self,
        full: crate::Forces,
        sustained: crate::Forces,
        x: &[f64],
        rule: super::Spacing,
    ) -> Result<crate::layered::Service<Layer>, String> {
        OrientedSection::new(&self.shell, &self.layout(x)?)?.service(full, sustained, rule)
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
        let active = self.active_rows(x);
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
    /// Экспериментальный режим по умолчанию. Совместное изменение площадей
    /// с аналитической касательной на поздних шагах пробного решения ПС1.
    pub fn design_strength(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        self.design_strength_stable(demands)
    }
    /// G + J. При ошибке совместного поиска с J повторяем обычный G.
    pub fn design_strength_joint_jacobian(
        &self,
        demands: &[Demand],
    ) -> Result<GroupDesign, String> {
        self.run_start(demands, Start::Independent, Transport::JointJacobian)
            .or_else(|_| {
                pr::bump(pr::DesignRetry);
                self.design_strength_joint(demands)
            })
    }
    /// G+J with repeated search directions handled before the nonlinear check.
    /// The physical acceptance check is always cold and uses the exact layout.
    pub fn design_strength_stable(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        self.run_start(demands, Start::Independent, Transport::StableJoint)
            .or_else(|_| {
                pr::bump(pr::DesignRetry);
                self.design_strength_joint_jacobian(demands)
            })
    }
    fn analysis_rows(&self, x: &[f64]) -> Result<Vec<Layer>, String> {
        let mut rows = self.layout(x)?;
        for r in &mut rows {
            r.angle_deg = relative(r.angle_deg, self.basis);
        }
        Ok(rows)
    }
    /// Experimental ULS trials. Final verification always starts cold.
    pub fn design_strength_warm(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        self.run_start(demands, Start::Independent, Transport::Warm)
            .or_else(|_| {
                pr::bump(pr::WarmRetry);
                self.by_start(demands, Start::Independent)
            })
    }
    pub fn design_strength_predictor(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        self.run_start(demands, Start::Independent, Transport::Analytic)
            .or_else(|_| {
                pr::bump(pr::WarmRetry);
                self.by_start(demands, Start::Independent)
            })
    }
    /// Trial-only ray classification; the returned design always passes the original check.
    pub fn design_strength_deferred(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        self.run_start(demands, Start::Independent, Transport::Deferred)
            .or_else(|_| {
                pr::bump(pr::DesignRetry);
                self.by_start(demands, Start::Independent)
            })
    }
    /// Experimental coupled minimization. A failed final check restores D.
    pub fn design_strength_joint(&self, demands: &[Demand]) -> Result<GroupDesign, String> {
        self.run_start(demands, Start::Independent, Transport::Joint)
            .or_else(|_| {
                pr::bump(pr::DesignRetry);
                self.design_strength_deferred(demands)
            })
    }
    pub fn by_start(&self, demands: &[Demand], method: Start) -> Result<GroupDesign, String> {
        self.run_start(demands, method, Transport::Cold)
    }

    fn run_start(
        &self,
        demands: &[Demand],
        method: Start,
        transport: Transport,
    ) -> Result<GroupDesign, String> {
        let cases = Cases::new(self, demands)?;
        // Scoped to one optimization. Keys follow the raw combination order
        // and four fixed slots (full, long, reversed full, reversed long).
        let coupled = matches!(
            transport,
            Transport::Joint | Transport::JointJacobian | Transport::StableJoint
        );
        let cuts = std::cell::RefCell::new(Vec::new());
        let building = std::cell::Cell::new(coupled);
        let deferred = transport.deferred();
        // Retain the joint optimizer and its cuts. Transfer only successful
        // equilibria across trial layouts of this same case and load branch.
        // Cases::check still verifies the final result with no seed bank.
        let analytic = matches!(transport, Transport::Analytic | Transport::StableJoint);
        let mut seeds = (analytic || matches!(transport, Transport::Warm)).then(|| Bank {
            analytic,
            rows: (0..cases.raw.len()).map(|_| Default::default()).collect(),
        });
        let mut trials = 0;
        // Первыми проверяем недавние отказы. Состав сочетаний не меняется.
        let mut first = 0;
        let mut memo = std::collections::HashMap::new();
        let mut test = |x: &[f64]| {
            trials += 1;
            pr::bump(pr::Trials);
            let key = x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            if let Some(ok) = memo.get(&key) {
                pr::bump(pr::Hit);
                return *ok;
            }
            let ok = cases
                .check_first(
                    self,
                    x,
                    &mut first,
                    seeds.as_mut(),
                    transport,
                    building.get().then_some(&cuts),
                )
                .is_ok();
            if !ok {
                pr::bump(pr::Rejected);
            }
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

            let prop = |test: &mut dyn FnMut(&[f64]) -> bool| {
                [0.025, 0.05, 0.1, 0.2, 0.4, 0.65, 0.85, 1.]
                    .into_iter()
                    .map(|f| self.grow(&lo, f))
                    .find(|x| test(x))
            };
            let x = if method == Start::Independent {
                self.independent_start(
                    &lo,
                    &cases,
                    &mut test,
                    matches!(transport, Transport::StableJoint),
                )
                .or_else(|| prop(&mut test))
            } else {
                prop(&mut test)
            };
            let compare = x.is_some() && method == Start::Both;
            best = match x {
                Some(x) => x,
                None if method != Start::Independent => self
                    .independent_start(
                        &lo,
                        &cases,
                        &mut test,
                        matches!(transport, Transport::StableJoint),
                    )
                    .ok_or("Нет допустимого старта ПС1")?,
                None => return Err("Нет допустимого старта ПС1".into()),
            };
            if coupled {
                self.joint(
                    &mut best,
                    &cuts,
                    &building,
                    &mut test,
                    matches!(transport, Transport::StableJoint)
                        || (cases.wall.is_some() && matches!(transport, Transport::JointJacobian)),
                );
            } else {
                self.refine(&mut best, &mut test);
            }
            if compare {
                if let Some(mut other) = self.independent_start(
                    &lo,
                    &cases,
                    &mut test,
                    matches!(transport, Transport::StableJoint),
                ) {
                    self.refine(&mut other, &mut test);
                    let cost = |a: &[f64]| {
                        self.groups
                            .iter()
                            .zip(a)
                            .map(|(g, q)| g.layer_ids.len() as f64 * q)
                            .sum::<f64>()
                    };
                    if cost(&other) < cost(&best) {
                        best = other;
                    }
                }
            }
        }
        if deferred {
            pr::bump(pr::FinalCold);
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
        stable: bool,
    ) -> Option<Vec<f64>> {
        pr::bump(pr::Independent);
        let _independent = pr::span(pr::IndependentNs);
        if self.groups.len() < 2 {
            return None;
        }
        let mut a = lo.to_vec();
        for _ in 0..24 {
            let rows = self.analysis_rows(&a).ok()?;
            let sh = Shell {
                second_order: true,
                ..self.shell
            };
            let sec = OrientedSection::new(&sh, &rows).ok()?;
            let corrected;
            let states = if let Some(g) = &cases.wall {
                let iy = wall_inertia(&rows, sh.thickness_mm);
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
                    let core = &sec.core;
                    let goal = core.target(load).ok()?;
                    if goal == [0.; 6] {
                        continue;
                    }
                    pr::bump(pr::Predict);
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
                    // Do not skip the elastic forecast. Only the repeated solve
                    // with real steel may be ruled out by the work inequality.
                    if v.passed()
                        && !(stable && self.excludes_equilibrium(&sec, load, k % 2 == 1))
                        && core.newton(goal, m, v.q).is_some_and(|s| s.passed())
                    {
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
            // Only the elastic proposal is normalized, before applying
            // band limits. Preserve supplied minima and monotone growth.
            if stable {
                for ((v, g), &old) in next.iter_mut().zip(&self.groups).zip(&a) {
                    if *v > old {
                        *v = ((*v * 1e8).round() / 1e8).clamp(old, g.max_cm2);
                    }
                }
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
        pr::bump(pr::Refine);
        let _refine = pr::span(pr::RefineNs);
        // Каждый пробный вектор сразу раскрывается во все физические ряды.
        // Уточняем только до подтверждённой стороны границы ПС1.
        let reduce = |a: &mut Vec<f64>, test: &mut dyn FnMut(&[f64]) -> bool| {
            pr::bump(pr::Reduce);
            let _reduce = pr::span(pr::ReduceNs);
            for (j, g) in self.groups.iter().enumerate() {
                let (mut l, mut r) = (g.min_cm2, a[j]);
                if l == r {
                    continue;
                }
                a[j] = l;
                pr::bump(pr::ReduceTrials);
                if test(a) {
                    continue;
                }
                while r - l > 0.001 {
                    a[j] = (l + r) * 0.5;
                    pr::bump(pr::ReduceTrials);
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
                    pr::bump(pr::ExchangeTrials);
                    if test(&a) {
                        pr::bump(pr::ExchangeHit);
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

fn relative(a: f64, b: f64) -> f64 {
    let t = (a - b).rem_euclid(180.);
    // Remove round-off from subtracting jointly rotated input angles.
    if (t - 90.).abs() < 1e-12 {
        90.
    } else if t.min(180. - t) < 1e-12 {
        0.
    } else {
        t
    }
}
// The steel contribution to vertical bending stiffness contains one
// projection for strain and another for the vertical force component.
fn wall_weight(row: &Layer) -> f64 {
    super::direction(row.angle_deg)[1].powi(2)
}
fn wall_inertia(rows: &[Layer], h: f64) -> f64 {
    rows.iter()
        .map(|r| 1e-4 * r.area_cm2 * ((h * 0.5 - r.cover_mm) / 1000.).powi(2) * wall_weight(r))
        .sum()
}
fn transform(mut f: crate::Forces, angle: f64) -> crate::Forces {
    let (s, c) = angle.to_radians().sin_cos();
    let (u, v, w) = (c * c, s * s, c * s);
    for a in [&mut f.n, &mut f.m] {
        let [x, y, t] = *a;
        *a = [
            u * x + v * y + 2. * w * t,
            v * x + u * y - 2. * w * t,
            (u - v) * t - w * (x - y),
        ];
    }
    f
}
struct Cases {
    raw: Vec<Combined>,
    wall: Option<Group>,
}
impl Cases {
    fn new(plan: &GroupPlan, d: &[Demand]) -> Result<Self, String> {
        pr::bump(pr::Prepare);
        let _prepare = pr::span(pr::PrepareNs);
        let s = &plan.shell;
        // One change of coordinates per batch for every arrangement.
        // The wall correction uses the physical vertical as local Y.
        let mut local = d.to_vec();
        for row in &mut local {
            for f in [
                &mut row.design,
                &mut row.design_long,
                &mut row.normative,
                &mut row.normative_long,
            ] {
                *f = transform(*f, plan.basis);
            }
        }
        let input = s.input(&local)?;
        let raw = crate::combinations(&input)?;
        plan.check_shear_in_bar_axes(d)?;
        for c in &raw {
            if let Some(e) = c.wall_errors.get(&0) {
                return Err(format!("Сочетание {}. {e}", c.id));
            }
        }
        let wall = if s.wall.is_some() && !s.second_order {
            if !plan.projected_wall_stiffness
                && plan
                    .rows
                    .iter()
                    .any(|r| !matches!(relative(r.angle_deg, plan.basis), 0. | 90.))
            {
                return Err("Для наклонных рядов стены передайте усилия с учётом второго порядка или явно включите экспериментальную проекцию жёсткости".into());
            }
            Some(input.groups[0].clone())
        } else {
            None
        };
        Ok(Self { raw, wall })
    }
    fn check(&self, plan: &GroupPlan, x: &[f64]) -> Result<(), String> {
        self.check_first(plan, x, &mut 0, None, Transport::Cold, None)
    }
    fn check_first(
        &self,
        plan: &GroupPlan,
        x: &[f64],
        first: &mut usize,
        mut seeds: Option<&mut Bank>,
        transport: Transport,
        cuts: Option<&std::cell::RefCell<Vec<joint::Cut>>>,
    ) -> Result<(), String> {
        pr::bump(pr::Check);
        let _check = pr::span(pr::CheckNs);
        let rows = plan.analysis_rows(x)?;
        let shell = Shell {
            second_order: true,
            ..plan.shell
        };
        let raw_section = OrientedSection::new(&shell, &rows)?;
        let shared;
        let section = if seeds.as_ref().is_some_and(|s| s.analytic) {
            shared = Some(Rc::new(raw_section));
            shared.as_deref().unwrap()
        } else {
            shared = None;
            &raw_section
        };
        let corrected;
        let mut wall = None;
        let cases = if let Some(g) = &self.wall {
            let iy = wall_inertia(&rows, shell.thickness_mm);
            let (loads, eff) = crate::wall::fixed_rows(g, &self.raw, iy)?;
            corrected = loads;
            wall = Some((iy, eff));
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
                if transport.deferred() && pr::audit_enabled() {
                    eprintln!("candidate={x:?} combination={} branch={k}", c.id);
                }
                let previous = seeds.as_ref().and_then(|v| v.rows[idx][k].as_ref());
                let mut ray = None;
                let result = section.trial_strength(
                    load,
                    k % 2 == 1,
                    previous,
                    transport,
                    cuts.map(|_| &mut ray),
                );
                if let Some(buffer) = cuts {
                    // On the plastic plateau the full-load solver can find a state
                    // beyond the strain limit or reach the ray limit first. Build
                    // the search plane at the same boundary in both cases. This
                    // never changes the verdict of the trial or the cold check.
                    if ray.is_none()
                        && matches!(transport, Transport::StableJoint)
                        && crate::layered::MODE.get() == crate::layered::Displacement::Scalar
                        && result.as_ref().is_ok_and(|sol| {
                            !sol.passed()
                                && (0..section.core.rows.len())
                                    .any(|i| section.core.strain_at(i, sol.q).abs() > 25.)
                        })
                    {
                        let stage = if k % 2 == 1 {
                            crate::layered::Stage::Sustained
                        } else {
                            crate::layered::Stage::Design
                        };
                        if let Some(crate::layered::StrengthReport::Exhausted(limit)) =
                            section.core.trial_report(section.core.target(load)?, stage)
                        {
                            ray = Some(limit);
                        }
                    }
                    let failure = if let Some(limit) = ray {
                        Some((limit.exceeded.q, Some((limit.lambda, limit.admissible.q))))
                    } else {
                        result
                            .as_ref()
                            .ok()
                            .filter(|v| !v.passed())
                            .map(|s| (s.q, None))
                    };
                    if let Some((q, point)) = failure {
                        let long = k % 2 == 1;
                        let mut slope = 0.;
                        if let Some((iy, effects)) = &wall {
                            if let Some(w) = effects.iter().find(|e| {
                                e.combination == c.id
                                    && e.reverse == (k >= 2)
                                    && e.long_term == long
                            }) {
                                let ref_d = 140000000. * (shell.thickness_mm / 1000.).powi(3) / 12.;
                                let factor = (ref_d - w.d_kn_m2) / (ref_d - 140000000. * iy);
                                slope = -w.my_kn_m_per_m * (w.eta - 1.) * factor / w.d_kn_m2;
                            }
                        }
                        let wall_derivative = (slope != 0.).then(|| {
                            let mut vertical = crate::Forces::default();
                            vertical.m[1] = slope;
                            (rows.as_slice(), vertical)
                        });
                        if let Some(cut) =
                            plan.failure_plane(x, section, load, long, q, point, wall_derivative)
                        {
                            pr::bump(pr::Plane);
                            buffer.borrow_mut().push(cut);
                        }
                    }
                }
                let sol = result.map_err(|e| {
                    *first = idx;
                    format!("Сочетание {}. {e}", c.id)
                })?;
                if sol.passed() {
                    if let Some(v) = seeds.as_mut() {
                        v.rows[idx][k] = Some(Seed {
                            q: sol.q,
                            base: shared.clone(),
                            jacobian: Default::default(),
                        });
                    }
                } else {
                    *first = idx;
                    let material = match (sol.compression_exceeded, sol.steel_exceeded) {
                        (true, true) => "бетона и арматуры",
                        (true, false) => "бетона",
                        _ => "арматуры",
                    };
                    let action = if k % 2 == 1 {
                        "длительное"
                    } else {
                        "полное"
                    };
                    return Err(format!(
                        "Сочетание {}, {action} воздействие. Превышены деформации {material}",
                        c.id
                    ));
                }
            }
        }
        Ok(())
    }
}

use crate::layered::profile as pr;
