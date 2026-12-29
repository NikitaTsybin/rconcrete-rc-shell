//! Ряды произвольных направлений и группы подбора, только механика ПС1.
//! Ось задаётся в общей системе оболочки, ширина для площади нормальна к стержням.
mod groups;
use super::{Derivatives, Load, Row, Section, Shell, Solution, Stage, State};
use crate::{ndm, Duration};
pub use groups::{AreaGroup, GroupDesign, GroupPlan};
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
    Ok(if a == 180. { 0. } else { a })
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
    frame: Option<Frame>,
}
impl OrientedSection {
    pub fn new(shell: &Shell, input: &[Layer]) -> Result<Self, String> {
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
        // Старый старт оставляем для ориентаций 0/90. На общий случай он не переносится.
        if rows.iter().all(|r| r.group < 4) {
            vectors.clear();
        }
        let frame = if vectors.is_empty() {
            None
        } else {
            Frame::orthogonal(h, shell.settings, &rows, &layers)
        };
        Ok(Self {
            frame,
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
        let target = self.core.target(load)?;
        let stage = if long {
            Stage::Sustained
        } else {
            Stage::Design
        };
        let m = self.core.material(stage);
        // У двух семейств матрица упругой арматуры имеет ранг не выше четырёх.
        // В собственных осях сетки доступен старт по двум парам N, M.
        // Полученные деформации — только старт. Все шесть уравнений и
        // предельные деформации проверяем в исходных координатах оболочки.
        let candidate = if let Some(frame) = &self.frame {
            let local = frame.local(target);
            frame
                .section
                .solve(local, stage, None)
                .and_then(|v| self.core.newton(target, m, frame.global(v.q)))
        } else {
            None
        };
        let sol = match candidate {
            Some(v) => v,
            None => match self.core.strength_report(load, long) {
                Ok(super::StrengthReport::Equilibrium(s)) => s,
                Ok(super::StrengthReport::Exhausted(limit)) => {
                    return Err(format!(
                        "ПС1 ({}): {limit}",
                        if long {
                            "длительная"
                        } else {
                            "полная"
                        }
                    ))
                }
                Err(error) => {
                    // Быстрый старт в осях сетки мог остановиться до прохода
                    // по лучу. При неопределённом исходе повторяем полный
                    // поиск по лучу в этих осях. Проверка всегда исходная.
                    let recovered = self.frame.as_ref().and_then(|frame| {
                        let [nx, ny, nxy, mx, my, mxy] = frame.local([
                            load.n[0], load.n[1], load.n[2], load.m[0], load.m[1], load.m[2],
                        ]);
                        let local_load = Load {
                            n: [nx, ny, nxy],
                            m: [mx, my, mxy],
                        };
                        match frame.section.strength_report(local_load, long).ok()? {
                            super::StrengthReport::Equilibrium(s) => {
                                self.core.newton(target, m, frame.global(s.q))
                            }
                            _ => None,
                        }
                    });
                    recovered
                        .or_else(|| {
                            // Переход на диагональные оси меняет старт и поиск длины
                            // шага. При подтверждённом пределе по лучу сюда не попадаем.
                            let frame = Frame::diagonal(self);
                            let local = frame.local(target);
                            frame
                                .section
                                .solve(local, stage, None)
                                .and_then(|v| self.core.newton(target, m, frame.global(v.q)))
                        })
                        .ok_or(error)?
                }
            },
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
        if self.vectors.is_empty() {
            if self.rows[i].axis() == 0 {
                [1., 0., 0.]
            } else {
                [0., 1., 0.]
            }
        } else {
            self.vectors[i]
        }
    }
    pub(super) fn strain_at(&self, i: usize, q: State) -> f64 {
        let r = &self.rows[i];
        if self.vectors.is_empty() {
            return r.strain(q);
        }
        let p = self.vectors[i];
        (0..3).map(|j| p[j] * (q[j] + r.t * q[j + 3])).sum()
    }
    pub(super) fn bar_delta(&self, i: usize, q: State, m: super::Material) -> [f64; 3] {
        let mut delta = super::kernel::stress_at(q, self.rows[i].t, m).map(|s| -s);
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
struct Frame {
    section: Section,
    cos2: f64,
    sin2: f64,
}
impl Frame {
    fn diagonal(original: &OrientedSection) -> Self {
        let axis = original.layers[0].angle_deg - 45.;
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

    fn orthogonal(
        h: f64,
        settings: super::Settings,
        rows: &[Row],
        layers: &[Layer],
    ) -> Option<Self> {
        let axis = layers[0].angle_deg;
        let mut rows = rows.to_vec();
        for (r, bar) in rows.iter_mut().zip(layers) {
            let diff = (bar.angle_deg - axis).abs();
            let j = if diff == 0. {
                0
            } else if (diff - 90.).abs() < 1e-12 {
                2
            } else {
                return None;
            };
            r.group = j + usize::from(bar.face == Face::PlusZ);
        }
        let (sin2, cos2) = (2. * axis).to_radians().sin_cos();
        Some(Self {
            section: Section {
                h,
                settings,
                rows,
                within_area_limits: false,
                vectors: Vec::new(),
            },
            cos2,
            sin2,
        })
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
