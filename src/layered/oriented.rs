//! Ряды произвольных направлений и группы подбора, ПС1 и экспериментальная проверка ПС2.
//! Ось задаётся в общей системе оболочки, ширина для площади нормальна к стержням.
mod groups;
mod predictor;
use predictor::Seed;
mod normal;
use super::{Derivatives, Load, Row, Section, Shell, Solution, Stage, State};
use crate::{ndm, Duration};
pub use groups::{
    AreaGroup, GroupDesign, GroupPlan, GroupService, ServiceCheck, Start, Supplement,
};
pub use normal::{Direction, NormalEnvelope, NormalSearch, NormalWidth};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Face {
    MinusZ,
    PlusZ,
}

/// Один реальный ряд. Угол от X к Y в градусах, общий для обеих граней.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub id: u32,
    pub face: Face,
    pub cover_mm: f64,
    pub angle_deg: f64,
    pub area_cm2: f64,
    pub diameter_mm: f64,
    /// Общая площадь на один ряд. Без номера в подборе ряд фиксированный.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<u32>,
    /// Верхняя граница при подборе. Нижняя задаётся полем area_cm2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_area_cm2: Option<f64>,
}

#[derive(Debug, Clone, Copy)]
pub struct Projection {
    pub id: u32,
    pub z_mm: f64,
    pub area_cm2: f64,
}

fn angle(deg: f64) -> Result<f64, String> {
    if !deg.is_finite() {
        return Err("Угол должен быть конечным".into());
    }
    let a = deg.rem_euclid(180.);
    Ok(if a == 0. || a == 180. { 0. } else { a })
}
fn direction(deg: f64) -> [f64; 3] {
    if deg == 0. {
        return [1., 0., 0.];
    }
    if deg == 90. {
        return [0., 1., 0.];
    }
    let (s, c) = deg.to_radians().sin_cos();
    [c * c, s * s, c * s]
}

/// Закрытая обёртка исключает случайный вызов расчёта трещин с четырьмя группами.
/// Проверяется равновесие и предельные деформации, а не нормы армирования.
pub struct OrientedSection {
    core: Section,
    layers: Vec<Layer>,
}
impl OrientedSection {
    pub fn new(shell: &Shell, input: &[Layer]) -> Result<Self, String> {
        pr::bump(pr::Build);
        let _build = pr::span(pr::BuildNs);
        shell.validate_wall_mode()?;
        if shell.wall.is_some() && !shell.second_order {
            return Err("Для стены сначала учтите второй порядок и установите second_order".into());
        }
        let h = shell.thickness_mm;
        super::Settings {
            asbx: h / 4.,
            asby: h / 4.,
            astx: h / 4.,
            asty: h / 4.,
            ..shell.settings
        }
        .validate(h)?;
        if input.is_empty() {
            return Err("Не задана арматура".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        let mut rows = Vec::with_capacity(input.len());
        let mut layers = input.to_vec();
        let mut vectors = vec![];
        let mut occupied = 0.;
        for (i, r) in layers.iter_mut().enumerate() {
            if !ids.insert(r.id) {
                return Err(format!("Повторяется номер ряда {}", r.id));
            }
            if !(r.cover_mm > 0.
                && r.cover_mm < h / 2.
                && r.area_cm2 > 0.
                && r.area_cm2.is_finite()
                && (6.0..=40.).contains(&r.diameter_mm))
            {
                return Err(format!("Проверьте данные ряда {}", r.id));
            }
            r.angle_deg = angle(r.angle_deg)?;
            let side = usize::from(r.face == Face::PlusZ);
            let t = (1. - 2. * r.cover_mm / h) * if side == 0 { -1. } else { 1. };
            // Номера 4 и 5 нужны только для сообщения об исчерпании по лучу.
            let group = side
                + if r.angle_deg == 0. {
                    0
                } else if r.angle_deg == 90. {
                    2
                } else {
                    4
                };
            rows.push(Row {
                group,
                index: i,
                area: r.area_cm2,
                cover: r.cover_mm,
                diameter: r.diameter_mm,
                t,
            });
            vectors.push(direction(r.angle_deg));
            occupied += 0.1 * r.area_cm2;
        }
        if occupied >= h {
            return Err("Площадь стержней исчерпывает сечение".into());
        }
        Ok(Self {
            core: Section {
                h,
                settings: shell.settings,
                rows,
                within_area_limits: false,
                vectors,
            },
            layers,
        })
    }
    /// Преобразование существующих групп X−, X+, Y−, Y+ в список физических рядов.
    pub fn from_layout(shell: &Shell, layout: &super::RowLayout) -> Result<Self, String> {
        let mut input = Vec::new();
        for (g, bars) in layout.iter().enumerate() {
            for row in bars {
                if row.area_cm2 == 0. {
                    continue;
                }
                input.push(Layer {
                    group: None,
                    max_area_cm2: None,
                    id: input.len() as u32 + 1,
                    face: if g % 2 == 0 {
                        Face::MinusZ
                    } else {
                        Face::PlusZ
                    },
                    cover_mm: row.cover_mm,
                    angle_deg: if g < 2 { 0. } else { 90. },
                    area_cm2: row.area_cm2,
                    diameter_mm: row.diameter_mm.unwrap_or(shell.settings.diameter_mm),
                });
            }
        }
        Self::new(shell, &input)
    }
    pub fn layers(&self) -> &[Layer] {
        &self.layers
    }
    /// Деформации стержней в промилле, в исходном порядке.
    pub fn strains(&self, q: State) -> Vec<(u32, f64)> {
        self.layers
            .iter()
            .enumerate()
            .map(|(i, r)| (r.id, self.core.strain_at(i, q)))
            .collect()
    }
    pub fn resultants(&self, q: State, stage: Stage) -> Load {
        self.core.resultants(q, stage)
    }
    /// Столбцы по площадям следуют порядку входных рядов.
    pub fn derivatives(&self, q: State, stage: Stage) -> Derivatives {
        self.core.derivatives(q, stage)
    }
    pub fn strength(&self, load: Load, long: bool) -> Result<Solution, String> {
        self.trial_strength(load, long, None, groups::Transport::Cold, None)
    }

    fn trial_strength(
        &self,
        load: Load,
        long: bool,
        previous: Option<&Seed>,
        transport: groups::Transport,
        failed_ray: Option<&mut Option<super::RayLimit>>,
    ) -> Result<Solution, String> {
        pr::bump(pr::Strength);
        let _strength = pr::span(pr::StrengthNs);
        let target = self.core.target(load)?;
        let stage = if long {
            Stage::Sustained
        } else {
            Stage::Design
        };
        let m = self.core.material(stage);
        if let Some(seed) = previous {
            pr::bump(pr::WarmTry);
            let _warm = pr::span(pr::WarmNs);
            let (q, initial, predicted) = seed.start(&self.core, target, stage);
            match self.core.warm_trial(target, stage, q, initial) {
                Some(v)
                    if v.passed()
                        && !self.core.rows.iter().enumerate().any(|(i, _)| {
                            (self.core.strain_at(i, v.q).abs() - 25.).abs() < 1e-3
                        }) =>
                {
                    pr::bump(pr::WarmAccepted);
                    if predicted {
                        pr::bump(pr::PredictedAccepted);
                    }
                    return Ok(v);
                }
                Some(_) => pr::bump(pr::WarmExceeded),
                None => pr::bump(pr::WarmStalled),
            }
        }

        let sol = match if transport.deferred() {
            pr::bump(pr::TrialFast);
            if let Some(v) = self.core.primary_trial(
                target,
                stage,
                None,
                matches!(
                    transport,
                    groups::Transport::JointJacobian | groups::Transport::StableJoint
                ),
            ) {
                Ok(super::StrengthReport::Equilibrium(v))
            } else {
                match self.core.trial_report(target, stage) {
                    Some(result) => {
                        // Only an unambiguous limit away from the boundary can
                        // skip the reference path. Always recheck a recovered
                        // equilibrium so that competing branches cannot make
                        // an unresolved candidate look admissible.
                        let skip = matches!(&result,super::StrengthReport::Exhausted(l) if l.upper_lambda<1.-1e-4);
                        let audit = pr::audit_enabled();
                        if skip && !audit {
                            Ok(result)
                        } else {
                            let full = self.core.strength_report(load, long);
                            if audit {
                                let accepted = matches!(&result,super::StrengthReport::Equilibrium(s) if s.passed());
                                let baseline = matches!(&full,Ok(super::StrengthReport::Equilibrium(s)) if s.passed());
                                if accepted != baseline {
                                    eprintln!("trial={result:?} full={full:?} load={load:?} long={long} skip={skip}");
                                }
                            }
                            if skip {
                                Ok(result)
                            } else {
                                pr::bump(pr::Guarded);
                                full
                            }
                        }
                    }
                    None => {
                        pr::bump(pr::TrialFallback);
                        self.core.strength_report(load, long)
                    }
                }
            }
        } else {
            self.core.strength_report(load, long)
        } {
            Ok(super::StrengthReport::Equilibrium(s)) => s,
            Ok(super::StrengthReport::Exhausted(limit)) => {
                if let Some(slot) = failed_ray {
                    *slot = Some(limit);
                    return Err("Предел ПС1 на пробной раскладке".into());
                }
                return Err(format!(
                    "ПС1 ({}): {limit}",
                    if long {
                        "длительная"
                    } else {
                        "полная"
                    }
                ));
            }
            Err(error) => {
                let frame = Frame::diagonal(self);
                frame
                    .section
                    .solve(frame.local(target), stage, None)
                    .and_then(|v| self.core.newton(target, m, frame.global(v.q)))
                    .ok_or(error)?
            }
        };
        // Рядом с предельной деформацией арматуры малая ошибка усилий может
        // поменять знак запаса. Уточняем с теми же диаграммами и пределами.
        if self
            .core
            .rows
            .iter()
            .enumerate()
            .any(|(i, _)| (self.core.strain_at(i, sol.q).abs() - 25.).abs() < 1e-3)
        {
            let tol = 1e-10 + super::solver::norm(target) * 1e-11;
            if let Some(exact) = self.core.newton_system(
                target,
                sol.q,
                tol,
                true,
                |q| self.core.response(q, m),
                |q| self.core.tangent(q, m),
            ) {
                return Ok(exact);
            }
            // На развитой площадке вырожденная касательная может остановить
            // уточнение. Перезапускаем в других осях при той же нагрузке.
            let frame = Frame::diagonal(self);
            let rotated = frame.local(target);
            if let Some(other) = frame.section.solve(rotated, stage, None) {
                let exact = frame
                    .section
                    .newton_system(
                        rotated,
                        other.q,
                        tol,
                        true,
                        |q| frame.section.response(q, m),
                        |q| frame.section.tangent(q, m),
                    )
                    .unwrap_or(other);
                if let Some(s) = self.core.newton(target, m, frame.global(exact.q)) {
                    if s.residual < sol.residual {
                        return Ok(s);
                    }
                }
            }
        }
        Ok(sol)
    }
    pub fn project(&self, theta_deg: f64) -> Result<Vec<Projection>, String> {
        let theta = angle(theta_deg)?;
        Ok(self
            .layers
            .iter()
            .zip(&self.core.rows)
            .map(|(layer, b)| {
                let d = (theta - layer.angle_deg).abs();
                let factor = if d == 90. {
                    0.
                } else {
                    d.to_radians().cos().powi(2)
                };
                Projection {
                    id: layer.id,
                    z_mm: b.t * self.core.h / 2.,
                    area_cm2: b.area * factor,
                }
            })
            .collect())
    }
    /// Проверка одной выбранной полосы НДМ. Нагрузки поступают в осях оболочки.
    pub fn strip_strength(
        &self,
        load: Load,
        long: bool,
        theta_deg: f64,
    ) -> Result<ndm::State, String> {
        let ps = self.project(theta_deg)?;
        let mut covers = [f64::INFINITY; 2];
        let mut rows = vec![];
        for (p, l) in ps.iter().zip(&self.layers) {
            if p.area_cm2 < 1e-14 {
                continue;
            }
            let k = usize::from(l.face == Face::PlusZ);
            covers[k] = covers[k].min(l.cover_mm);
            rows.push((p.area_cm2, p.z_mm));
        }
        if !covers.iter().all(|x| x.is_finite()) {
            return Err("Для проверки полосы нужна ненулевая проекция на обеих гранях".into());
        }
        let s = self.core.settings;
        let mut strip = s.section(self.core.h, covers[0], covers[1], false);
        (if long {
            Duration::Sustained
        } else {
            Duration::Short
        })
        .apply(&mut strip, s.concrete_factors);
        strip
            .row_equilibrium(
                load.angle(angle(theta_deg)?.to_radians()),
                &rows,
                false,
                None,
            )
            .ok_or_else(|| "Не подтверждено равновесие полосы в допустимой области".into())
    }
}

impl Section {
    pub(super) fn vector(&self, i: usize) -> [f64; 3] {
        self.vectors[i]
    }
    pub(super) fn strain_at(&self, i: usize, q: State) -> f64 {
        let r = &self.rows[i];
        let p = self.vectors[i];
        (0..3).map(|j| p[j] * (q[j] + r.t * q[j + 3])).sum()
    }
    pub(super) fn bar_delta(&self, i: usize, q: State, m: super::Material) -> [f64; 3] {
        let mut delta = super::subtract(q, self.rows[i].t, self.vector(i), m).map(|x| -x);
        let stress = (200. * self.strain_at(i, q)).clamp(-m.rsc, m.rs);
        let p = self.vector(i);
        for j in 0..3 {
            delta[j] += stress * p[j];
        }
        delta
    }
}

// Матрицы преобразования для усилий и деформаций различаются:
// в векторе деформаций стоит инженерный сдвиг γ = 2 εxy.
pub(super) struct Frame {
    section: Section,
    cos2: f64,
    sin2: f64,
}
impl Frame {
    // Только повторный старт. Проверка приёмки остаётся в исходных осях.
    pub(super) fn cracked_seed(&self, goal: super::Forces) -> Option<State> {
        self.section
            .solve(self.local(goal), Stage::Cracked, None)
            .map(|s| self.global(s.q))
    }

    pub(super) fn diagonal(original: &OrientedSection) -> Self {
        let axis = original
            .layers
            .iter()
            .min_by_key(|r| r.id)
            .unwrap()
            .angle_deg
            - 45.;
        let (sin2, cos2) = (2. * axis).to_radians().sin_cos();
        let mut rows = original.core.rows.clone();
        let vectors = rows
            .iter_mut()
            .zip(&original.layers)
            .map(|(r, b)| {
                let a = (b.angle_deg - axis).rem_euclid(180.);
                r.group = usize::from(b.face == Face::PlusZ)
                    + if a == 0. {
                        0
                    } else if a == 90. {
                        2
                    } else {
                        4
                    };
                direction(a)
            })
            .collect();
        Self {
            section: Section {
                h: original.core.h,
                settings: original.core.settings,
                rows,
                vectors,
                within_area_limits: false,
            },
            sin2,
            cos2,
        }
    }

    fn local(&self, mut f: super::Forces) -> super::Forces {
        for a in f.as_chunks_mut::<3>().0 {
            let (mean, d, t) = ((a[0] + a[1]) * 0.5, (a[0] - a[1]) * 0.5, a[2]);
            let v = self.cos2 * d + self.sin2 * t;
            a[0] = mean + v;
            a[1] = mean - v;
            a[2] = self.cos2 * t - self.sin2 * d;
        }
        f
    }
    fn global(&self, mut q: State) -> State {
        for a in q.as_chunks_mut::<3>().0 {
            let (mean, d, g) = ((a[0] + a[1]) * 0.5, (a[0] - a[1]) * 0.5, a[2]);
            let v = self.cos2 * d - self.sin2 * g * 0.5;
            a[0] = mean + v;
            a[1] = mean - v;
            a[2] = self.cos2 * g + 2. * self.sin2 * d;
        }
        q
    }
}

/// Экспериментальные способы расчёта расстояния между трещинами.
/// Оба учитывают только растянутые ряды на рассматриваемой грани.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Spacing {
    /// Только то же физическое направление.
    Parallel,
    /// Проекции площадей и A/d на ось каждого ряда с весом cos²(Δα).
    Projected,
}
impl Spacing {
    pub(super) fn weight(self, p: [f64; 3], r: [f64; 3]) -> f64 {
        // p и r представляют диады единичных векторов. Совпадение
        // проверяем по компонентам, чтобы не терять малую разность углов.
        if (0..3).all(|k| (p[k] - r[k]).abs() <= 1e-14) {
            return 1.;
        }
        if self == Self::Parallel {
            return 0.;
        }
        let dot = p[0] * r[0] + p[1] * r[1] + 2. * p[2] * r[2];
        if dot <= 1e-15 {
            0.
        } else {
            dot.min(1.)
        }
    }
}
impl OrientedSection {
    /// ПС2 для одной пары нормативных воздействий S и SL.
    /// Возвращает раскрытия вдоль физических рядов, не ширину по нормали к трещине.
    pub fn service(
        &self,
        full: Load,
        sustained: Load,
        rule: Spacing,
    ) -> Result<super::Service<Layer>, String> {
        self.core
            .service_for(full, sustained, rule, &self.layers, Some(self))
    }
}

use crate::layered::profile as pr;
