//! Исследовательский критерий по нормали к трещине. Не заменяет проверку стали.
mod jump;
mod sweep;
use super::{Face, Layer, OrientedSection};
use crate::layered::{Load, Service, Stage, State};

#[derive(Clone, Copy, Debug, Default)]
pub struct NormalWidth {
    pub strain_permille: f64,
    pub strain_crc_permille: f64,
    pub tension_cm2: f64,
    pub spacing_mm: f64,
    pub phi3: f64,
    pub psi: f64,
    /// Фактически использованная деформация с учётом ψ, в промилле.
    pub effective_permille: f64,
    /// Касательное смещение открытой трещины в пробной кинематической схеме.
    pub slip_mm: f64,
    /// 4 det / tr² матрицы по стержням. Ноль при потере ранга.
    pub rank_index: f64,
    pub width_mm: f64,
}
#[derive(Clone, Copy, Debug)]
pub struct Direction {
    pub face: Face,
    /// Угол нормали от X к Y по модулю 180 градусов.
    pub angle_deg: f64,
    pub cover_mm: f64,
    pub full: NormalWidth,
    pub sustained: NormalWidth,
    pub long_mm: f64,
    pub short_mm: f64,
}
impl Direction {
    fn width(self, i: usize) -> f64 {
        if i == 0 {
            self.long_mm
        } else {
            self.short_mm
        }
    }
}

#[derive(Debug)]
pub struct NormalEnvelope {
    pub long: Direction,
    pub short: Direction,
    /// Результат прохода без локального уточнения.
    pub grid_mm: [f64; 2],
    pub utilization: f64,
    /// Положительная деформация в направлении без растянутой арматуры.
    /// При таком состоянии результат диагностический.
    pub unsupported: bool,
    /// Экспериментальный режим с ls=400 мм фактически понадобился.
    pub used_400: bool,
    pub overstress: bool,
}
impl NormalEnvelope {
    pub fn passed(&self) -> bool {
        !self.unsupported && !self.overstress && self.utilization <= 1. + 1e-8
    }
}

// Проекция суммы диад на нормаль n. Коэффициенты при cos², sin² и sin cos.
#[derive(Clone, Copy, Default)]
struct Tensor([f64; 3]);
impl Tensor {
    fn add(&mut self, p: [f64; 3], a: f64) {
        self.0[0] += a * p[0];
        self.0[1] += a * p[1];
        self.0[2] += 2. * a * p[2];
    }
    fn value(self, p: [f64; 3]) -> f64 {
        self.0[0] * p[0] + self.0[1] * p[1] + self.0[2] * p[2]
    }
}
#[derive(Clone, Copy, Default)]
struct Area {
    a: Tensor,
    perimeter: Tensor,
    // Суммируем после расчёта ψ каждого растянутого физического ряда.
    elastic: Tensor,
    corrected: Tensor,
}
#[derive(Clone, Copy, Default)]
struct Band {
    all: Tensor,
    moment: Tensor,
    tension: [Area; 2],
}
#[derive(Clone, Copy)]
struct Branch {
    applied: State,
    before: State,
    after: State,
}
fn components(q: State, p: [f64; 3]) -> (f64, f64) {
    (
        Tensor([q[0], q[1], q[2]]).value(p),
        Tensor([q[3], q[4], q[5]]).value(p),
    )
}

#[derive(Clone)]
pub struct NormalSearch {
    crossing_bars: bool,
    jump_weight: Option<f64>,
    observations: [[Vec<jump::Observation>; 2]; 2],
    bands: [Band; 2],
    states: [Option<Branch>; 2],
    h: f64,
    transition: f64,
    limits: [f64; 2],
    overstress: bool,
}
impl OrientedSection {
    /// Фиксируем равновесие один раз. В угловом проходе НДМ не вызывается.
    pub fn normal_search(
        &self,
        full: Load,
        sustained: Load,
    ) -> Result<(Service<Layer>, NormalSearch), String> {
        self.normal_seeded(full, sustained, [None; 2])
    }
    pub(super) fn normal_seeded(
        &self,
        full: Load,
        sustained: Load,
        previous: crate::layered::service::Pair,
    ) -> Result<(Service<Layer>, NormalSearch), String> {
        let rows = self.core.service_from(
            full,
            sustained,
            super::Spacing::Projected,
            &self.layers,
            Some(self),
            previous,
        )?;
        let mut observations: [[Vec<jump::Observation>; 2]; 2] = Default::default();
        let mut bands = [Band::default(); 2];
        for (i, r) in rows.rows.iter().enumerate() {
            let l = r.row;
            let p = self.core.vector(i);
            let side = usize::from(l.face == Face::PlusZ);
            let b = &mut bands[side];
            b.all.add(p, l.area_cm2);
            b.moment.add(p, l.area_cm2 * l.cover_mm);
            for (j, (u, w)) in b
                .tension
                .iter_mut()
                .zip([&r.full, &r.sustained])
                .enumerate()
            {
                if w.sigma > 0. {
                    if l.area_cm2 > 0. {
                        observations[side][j].push(jump::Observation {
                            p,
                            area: l.area_cm2,
                            t: (1. - 2. * l.cover_mm / self.core.h)
                                * if side == 0 { -1. } else { 1. },
                            psi: w.psi,
                        });
                    }
                    u.a.add(p, l.area_cm2);
                    u.perimeter.add(p, l.area_cm2 / l.diameter_mm);
                    // σ в МПа, Es = 200000 МПа, деформация в промилле.
                    let elastic = l.area_cm2 * w.sigma / 200.;
                    u.elastic.add(p, elastic);
                    u.corrected.add(p, elastic * w.psi);
                }
            }
        }
        let m = self.core.material(Stage::Before);
        let states = [
            (&rows.crack_full, &rows.full),
            (&rows.crack_sustained, &rows.sustained),
        ]
        .map(|(c, s)| {
            c.as_ref().map(|c| Branch {
                applied: s.q,
                before: c.before.q,
                after: c.after.q,
            })
        });
        let search = NormalSearch {
            crossing_bars: false,
            jump_weight: None,
            observations,
            bands,
            states,
            h: self.core.h,
            transition: 600. * m.rbt / m.eb,
            limits: [self.core.settings.acrcl, self.core.settings.acrcsh],
            overstress: rows.overstress,
        };
        Ok((rows, search))
    }
}
impl NormalSearch {
    /// Второй эксперимент. Те же решения НДМ, но вклад в раскрытие
    /// вычисляется по фактическим растянутым стержням данной грани.
    pub fn crossing_bars(&self) -> Self {
        Self {
            crossing_bars: true,
            jump_weight: None,
            ..self.clone()
        }
    }
    /// Обе нагрузки оцениваются на одной отметке для данной грани и нормали.
    #[inline(always)]
    fn evaluate<const SIMPLE: bool>(
        &self,
        side: usize,
        angle: f64,
        p: [f64; 3],
    ) -> (Direction, bool) {
        pr::bump(pr::Angles);
        let b = &self.bands[side];
        let total = b.all.value(p);
        let cover = if total > 1e-12 {
            b.moment.value(p) / total
        } else {
            0.
        };
        let t = (1. - 2. * cover / self.h) * if side == 0 { -1. } else { 1. };
        let mut unsupported = false;
        let [full, sustained] = std::array::from_fn(|i| {
            let Some(state) = self.states[i] else {
                return NormalWidth::default();
            };
            let (mid, bend) = components(state.applied, p);
            let eps = mid + t * bend;
            if eps <= 0. {
                return NormalWidth {
                    strain_permille: eps,
                    ..Default::default()
                };
            }
            let (a0, a1) = components(state.after, p);
            let crc = a0 + t * a1;
            let (v, k) = components(state.before, p);
            let top = v + k.abs();
            let xt = if top <= 0. {
                0.
            } else if v >= k.abs() {
                self.h
            } else {
                self.h * top / (2. * k.abs())
            };
            let height = xt.max(2. * cover).min(0.5 * self.h);
            let area = b.tension[i].a.value(p).max(0.);
            let u = b.tension[i].perimeter.value(p);
            let spacing = if area > 1e-12 && u > 0. {
                let d = crate::equivalent_diameter(area, u);
                (5. * height * d / area).clamp((10. * d).max(100.), (40. * d).min(400.))
            } else {
                // Нет растянутой проекции. В строгом режиме результат диагностический.
                if eps > 1e-9 {
                    unsupported = true;
                }
                400.
            };
            let phi3 = 1. + 0.2 * (1. + (mid - bend.abs()) / self.transition).clamp(0., 1.);
            // Вдоль нормали нет фиктивного стержня и отсечки по пределу стали.
            let psi = (1. - 0.8 * crc.max(0.) / eps).clamp(0.2, 1.);
            // strain_permille и strain_crc_permille всегда относятся к нормали.
            // Во втором варианте ψ в отчёте — взвешенный по усилиям коэффициент.
            let (mut slip_mm, mut rank_index) = (0., 0.);
            let (effective, psi) = if SIMPLE {
                (eps * psi, psi)
            } else if let Some(weight) = self.jump_weight {
                let [u, v, rank] =
                    jump::jump(&self.observations[side][i], state, p, t, psi, weight);
                slip_mm = 0.0005 * phi3 * spacing * v;
                rank_index = rank;
                (u, u / eps)
            } else if self.crossing_bars {
                let set = b.tension[i];
                if area <= 1e-12 || u <= 0. {
                    // Для отсутствующей проекции нет расчётного вклада.
                    // Неподтверждённое направление зафиксировано флагом выше.
                    (0., 0.)
                } else {
                    let [x, y, g] = set.a.0;
                    let ratio = |tensor: Tensor| {
                        if x + y - (x - y).hypot(g) <= 2e-12 {
                            // Одна семья. Сокращаем общий cos² до деления,
                            // чтобы не получить потерю точности у 90°.
                            (tensor.0[0] + tensor.0[1]) / (x + y)
                        } else {
                            tensor.value(p) / area
                        }
                    };
                    let e = ratio(set.elastic);
                    let corrected = ratio(set.corrected);
                    (corrected, if e > 0. { corrected / e } else { 0. })
                }
            } else {
                (eps * psi, psi)
            };
            NormalWidth {
                effective_permille: effective,
                slip_mm,
                rank_index,
                strain_permille: eps,
                strain_crc_permille: crc,
                tension_cm2: area,
                spacing_mm: spacing,
                phi3,
                psi,
                width_mm: if !SIMPLE && (self.crossing_bars || self.jump_weight.is_some()) {
                    0.0005 * phi3 * effective * spacing
                } else {
                    0.0005 * phi3 * psi * eps * spacing
                },
            }
        });
        (
            Direction {
                face: if side == 0 { Face::MinusZ } else { Face::PlusZ },
                angle_deg: angle.rem_euclid(180.),
                cover_mm: cover,
                full,
                sustained,
                long_mm: 1.4 * sustained.width_mm,
                short_mm: full.width_mm + 0.4 * sustained.width_mm,
            },
            unsupported,
        )
    }
    fn at(&self, side: usize, a: f64) -> (Direction, bool) {
        self.evaluate::<false>(side, a, super::direction(a.rem_euclid(180.)))
    }
    /// Проверка выбранной нормали. Флаг указывает на отсутствие растянутой проекции.
    pub fn along(&self, face: Face, angle_deg: f64) -> Result<(Direction, bool), String> {
        if !angle_deg.is_finite() {
            return Err("Угол должен быть конечным".into());
        }
        Ok(self.at(usize::from(face == Face::PlusZ), angle_deg))
    }
    /// В режиме по деформациям нормали даже при нулевой растянутой проекции
    /// ширина рассчитана с ls=400 мм. Разрешаем проверку по ней, сохраняя
    /// все остальные условия. Варианты по усилиям стержней не меняются.
    pub fn search_with_spacing_400(&self, divisions: usize) -> Result<NormalEnvelope, String> {
        let mut v = self.search(divisions)?;
        if v.unsupported && !self.crossing_bars && self.jump_weight.is_none() {
            v.used_400 = true;
            v.unsupported = false;
        }
        Ok(v)
    }
    /// Равномерная сетка на [0,180) с уточнением всех локальных пиков,
    /// включая переход через 0°. Сохраняем также чистый результат перебора.
    pub fn search(&self, divisions: usize) -> Result<NormalEnvelope, String> {
        if self.compact(divisions) {
            return Ok(self
                .fast_scan::<false, false>(divisions, &mut [0.; 2])
                .expect("full pass"));
        }
        self.scan::<false>(divisions, &mut [0.; 2])
    }
    pub(super) fn face_peaks(&self, divisions: usize) -> Result<[f64; 2], String> {
        let mut v = [0.; 2];
        if self.compact(divisions) {
            self.fast_scan::<true, false>(divisions, &mut v);
        } else {
            self.scan::<true>(divisions, &mut v)?;
        }
        Ok(v)
    }
    fn scan<const FACES: bool>(
        &self,
        divisions: usize,
        peaks: &mut [f64; 2],
    ) -> Result<NormalEnvelope, String> {
        pr::bump(pr::Search);
        let _search = pr::span(pr::SearchNs);
        if !(12..=18000).contains(&divisions) {
            return Err("Задайте от 12 до 18000 направлений".into());
        }
        let mut best = [self.at(0, 0.).0; 2];
        let mut grid = [0_f64; 2];
        let mut unsupported = false;
        let step = 180. / divisions as f64;
        if self.states.iter().any(Option::is_some) {
            for (side, peak) in peaks.iter_mut().enumerate() {
                let mut sample = |a: f64| {
                    let (r, flag) = self.at(side, a);
                    if FACES {
                        *peak = (*peak)
                            .max(r.long_mm / self.limits[0])
                            .max(r.short_mm / self.limits[1]);
                    }
                    unsupported |= flag;
                    r
                };
                // Вырожденная матрица растянутых площадей может иметь ровно одну
                // нулевую проекцию, которая не совпадает с узлом угловой сетки.
                for area in self.bands[side].tension {
                    let [x, y, g] = area.a.0;
                    if x + y > 0. && x + y - (x - y).hypot(g) <= 2e-12 {
                        let null = 0.5 * g.atan2(x - y).to_degrees() + 90.;
                        let missing = sample(null);
                        for (i, b) in best.iter_mut().enumerate() {
                            if missing.width(i) > b.width(i) {
                                *b = missing;
                            }
                        }
                    }
                }
                let mut prev = sample(-step);
                let mut current = sample(0.);
                for j in 0..divisions {
                    let a = j as f64 * step;
                    let next = sample((j + 1) as f64 * step);
                    for i in 0..2 {
                        let w = current.width(i);
                        grid[i] = grid[i].max(w);
                        if w > best[i].width(i) {
                            best[i] = current;
                        }
                        if w > 0.
                            && w >= prev.width(i)
                            && w >= next.width(i)
                            && (w > prev.width(i) || w > next.width(i))
                        {
                            let (mut l, mut r) = (a - step, a + step);
                            for _ in 0..32 {
                                let d = (r - l) / 3.;
                                let u = sample(l + d);
                                let v = sample(r - d);
                                if u.width(i) > best[i].width(i) {
                                    best[i] = u;
                                }
                                if v.width(i) > best[i].width(i) {
                                    best[i] = v;
                                }
                                if u.width(i) < v.width(i) {
                                    l += d;
                                } else {
                                    r -= d;
                                }
                            }
                        }
                    }
                    prev = current;
                    current = next;
                }
            }
        }
        Ok(NormalEnvelope {
            long: best[0],
            short: best[1],
            grid_mm: grid,
            used_400: false,
            unsupported,
            utilization: (best[0].long_mm / self.limits[0]).max(best[1].short_mm / self.limits[1]),
            overstress: self.overstress,
        })
    }
}

use crate::layered::profile as pr;
