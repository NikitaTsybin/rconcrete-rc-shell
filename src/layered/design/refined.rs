//! Уточнение добавок. Подтверждённое по прочности армирование задаёт
//! нижние границы. Все пробные состояния принадлежат одному КЭ.
use super::*;
use std::array::from_fn;
type Active = Vec<(usize, Service)>;
pub(super) fn sum(d: &Design) -> f64 {
    d.rows.iter().flatten().map(|b| b.area_cm2).sum()
}
fn cost(a: Areas) -> f64 {
    a.iter().sum()
}
fn peak(set: &Active) -> f64 {
    set.iter().map(|(_, v)| v.utilization).fold(0., f64::max)
}

struct Linearization {
    cuts: joint::Cuts,
    widths: Vec<(f64, Areas)>,
}
impl Linearization {
    fn new(job: &Search<'_>, s: &Section, active: &Active) -> Option<Self> {
        let mut cuts = joint::Cuts::default();
        let mut widths = Vec::new();
        for (i, v) in active {
            let d = job.demands[*i];
            let gradients = s.width_gradient(d.normative, d.normative_long, v).ok()?;
            for (row, g) in v.rows.iter().zip(gradients) {
                for (width, limit, dw) in [
                    (row.long_mm, s.settings.acrcl, g.long),
                    (row.short_mm, s.settings.acrcsh, g.short),
                ] {
                    let r = width / limit;
                    if r <= 0. {
                        continue;
                    }
                    let grad = dw.map(|x| x / limit);
                    if !grad.iter().all(|x| x.is_finite()) {
                        return None;
                    }
                    // Локально 1/r(a+p) ≈ 1/r(a) − grad(r)·p / r².
                    cuts.add(grad, r * (1. - r) - 2e-5);
                    widths.push((r, grad));
                }
            }
        }
        (!widths.is_empty()).then_some(Self { cuts, widths })
    }
    fn predicted(&self, p: Areas) -> f64 {
        self.widths
            .iter()
            .map(|(r, g)| {
                let diff = (0..4).map(|i| g[i] * p[i]).sum::<f64>();
                r / (1. - diff / r).max(0.1)
            })
            .fold(0., f64::max)
    }
}
impl Search<'_> {
    fn limited_step(&self, a: Areas, base: Areas, p: Areas, radius: f64) -> Areas {
        let (lo, hi, at) = self.bounds(a);
        // Ограничиваем длину всего вектора, сохраняя соотношение добавок.
        // Величины порядка 10⁻⁷ см²/м служат для перехода на правую ветвь.
        let mut t = 1.0_f64;
        for j in 0..4 {
            if p[j].abs() <= 1e-12 {
                continue;
            }
            let edge = if p[j] > 0. { hi[j] } else { -lo[j] };
            t = t.min((radius * a[j]).min(edge) / p[j].abs());
        }
        from_fn(|j| {
            let mut inc = t * p[j];
            if inc > 0. {
                if at[j] || self.bg[j].is_some_and(|b| a[j] <= b.area_cm2 + 1e-10) {
                    inc = inc.min(1e-7);
                } else if inc >= hi[j] - 1e-10 && hi[j] < self.max[j] - a[j] {
                    inc = hi[j] + 1e-7;
                }
            }
            (a[j] + inc).clamp(base[j], self.max[j])
        })
    }

    fn evaluate(&self, s: &mut service::ServiceSweep<'_>, i: usize) -> Option<Service> {
        let d = self.demands[i];
        let v = s.service(d.normative, d.normative_long).ok()?;
        (!v.overstress && v.utilization.is_finite()).then_some(v)
    }

    // Неактивные сочетания можно пропустить лишь во внутренних итерациях.
    fn certify(
        &self,
        s: &Section,
        a: Areas,
        base: Areas,
        uls: &[usize],
        active: &[(usize, Service)],
        iterations: usize,
    ) -> Option<Design> {
        let (mut long, mut short, mut ratio, mut critical) = (0_f64, 0_f64, 0_f64, None);
        let mut passed = s.within_area_limits;
        let mut sweep = service::ServiceSweep::new(s);
        for (i, d) in self.demands.iter().enumerate() {
            if zero(d.normative) && zero(d.normative_long) {
                continue;
            }
            let extra;
            let v = if let Some((_, v)) = active.iter().find(|(k, _)| *k == i) {
                v
            } else {
                extra = self.evaluate(&mut sweep, i)?;
                &extra
            };
            passed &= v.passed();
            long = long.max(v.long_mm);
            short = short.max(v.short_mm);
            if v.utilization > ratio {
                ratio = v.utilization;
                critical = Some(d.id);
            }
        }
        if !passed {
            return None;
        }
        let ok = self.check_strength(a, uls).is_ok();
        ok.then(|| Design {
            warnings: self.shell.layout_warnings(a),
            strength: self.layout(base),
            rows: self.layout(a),
            long_mm: long,
            short_mm: short,
            critical,
            iterations,
        })
    }

    // Увеличение одного ряда ради раскрытия может перегрузить сжатый бетон.
    // Возвращаемся к допустимому по ПС1 основанию, ограничиваем совместно
    // приращения по деформациям и раскрытию. Никаких данных соседних КЭ.
    pub(super) fn coupled_top_up(
        &self,
        base: Areas,
        uls: &[usize],
        failed: usize,
        mut iterations: usize,
    ) -> Option<Design> {
        let mut a = base;
        let mut strength = vec![failed];
        let mut service = Vec::new();
        let mut saved = None;
        for _ in 0..12 {
            let Some(s) = self.section(a).ok() else { break };
            let mut active = Vec::new();
            let mut passed = true;
            let mut sweep = service::ServiceSweep::new(&s);
            for (i, d) in self.demands.iter().enumerate() {
                if zero(d.normative) && zero(d.normative_long) {
                    continue;
                }
                let Some(v) = self.evaluate(&mut sweep, i) else {
                    return saved;
                };
                if !v.passed() {
                    passed = false;
                    if !service.contains(&i) {
                        service.push(i);
                    }
                }
                if service.contains(&i) {
                    active.push((i, v));
                }
            }
            if passed {
                if let Err(i) = self.check_strength(a, uls) {
                    if !strength.contains(&i) {
                        strength.push(i);
                    }
                } else {
                    if saved.as_ref().is_some_and(|d| sum(d) <= cost(a) + 1e-6) {
                        break;
                    }
                    saved = self.certify(&s, a, base, uls, &active, iterations);
                }
            }
            let Some(mut model) = Linearization::new(self, &s, &active) else {
                break;
            };
            if self
                .include_strength(&s, a, &strength, &mut model.cuts)
                .is_none()
            {
                break;
            }
            let lo = from_fn(|j| base[j] - a[j]);
            let hi = from_fn(|j| self.max[j] - a[j]);
            let Some(step) = model.cuts.active_step((cost(a) * 0.1).max(0.1), lo, hi) else {
                break;
            };
            if !step.iter().all(|v| v.is_finite()) {
                break;
            }
            let next = self.limited_step(a, base, step, 0.3);
            if saved.is_some() && cost(next) >= cost(a) - 1e-4 || next == a {
                break;
            }
            a = next;
            iterations += 1;
        }
        saved
    }

    pub(super) fn polish(
        &self,
        base: Areas,
        uls: &[usize],
        mut active: Active,
        mut iterations: usize,
    ) -> Option<Design> {
        let mut a = base;
        let mut s = self.section(a).ok()?;
        let mut radius = 0.20_f64;
        let mut ready = None;
        let mut reverse = 0;
        for _ in 0..10 {
            let r = peak(&active);
            let accepted = active.iter().all(|(_, v)| v.passed());
            if accepted {
                if ready.is_none_or(|old| cost(a) < cost(old)) {
                    ready = Some(a);
                }
                reverse += 1;
                if reverse > 2 {
                    break;
                }
            }
            let Some(mut model) = Linearization::new(self, &s, &active) else {
                break;
            };
            // Верхний предел группы глобальный. Не заставляем другую группу
            // компенсировать нехватку до границы текущего ряда.
            let scale = (cost(a) * 0.1).max(0.1);
            let lo = from_fn(|j| base[j] - a[j]);
            let hi = from_fn(|j| self.max[j] - a[j]);
            let Some(p) = model.cuts.active_step(scale, lo, hi) else {
                break;
            };
            if !p.iter().all(|x| x.is_finite()) {
                break;
            }
            let b = self.limited_step(a, base, p, radius);
            let delta = from_fn(|j| b[j] - a[j]);
            if accepted && cost(b) >= cost(a) - 0.001 {
                break;
            }
            if delta.iter().all(|x| x.abs() < 1e-10) {
                break;
            }
            iterations += 1;
            let Ok(sec) = self.section(b) else {
                break;
            };
            let mut sweep = service::ServiceSweep::new(&sec);
            let Some(next) = active
                .iter()
                .map(|(i, _)| Some((*i, self.evaluate(&mut sweep, *i)?)))
                .collect::<Option<Active>>()
            else {
                radius *= 0.5;
                continue;
            };
            let actual = peak(&next);
            let forecast = model.predicted(delta);
            let error = (forecast - actual).abs();
            let intended = (r - forecast).abs().max(0.01);
            if error > 0.5 * intended {
                radius = (0.5 * radius).max(0.01);
            } else if error < 0.15 * intended {
                radius = (1.4 * radius).min(0.3);
            }
            if actual > r.max(1.) + 0.02 && cost(b) > cost(a) && radius > 0.01 {
                radius *= 0.5;
                continue;
            }
            a = b;
            s = sec;
            active = next;
        }
        // Включаем последнюю пробу даже при исчерпании лимита.
        if active.iter().all(|(_, v)| v.passed()) && ready.is_none_or(|old| cost(a) < cost(old)) {
            ready = Some(a);
        }
        let b = ready?;
        let s = self.section(b).ok()?;
        self.certify(
            &s,
            b,
            base,
            uls,
            if b == a { &active } else { &[] },
            iterations,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn scaled_step_keeps_direction_at_row_end_and_strength_floor() {
        let limits = from_fn(|_| {
            vec![
                BarRow {
                    cover_mm: 35.,
                    area_cm2: 12.,
                    diameter_mm: Some(16.),
                },
                BarRow {
                    cover_mm: 80.,
                    area_cm2: 48.,
                    diameter_mm: Some(28.),
                },
            ]
        });
        let job = Search {
            wall: None,
            shell: Shell::plate(300., Settings::default()),
            demands: &[],
            limits: &limits,
            bg: [None; 4],
            min: [3.; 4],
            max: [60.; 4],
        };
        let base = [8., 8., 11.5, 9.];
        let next = job.limited_step(base, base, [4., 0., 2., 0.], 0.2);
        assert!((next[0] - 9.).abs() < 1e-10);
        assert!(next[2] > 12. && next[2] < 12.000001);
        let rows = job.layout(next);
        assert_eq!(rows[2].len(), 2);
        assert_eq!(rows[2][1].cover_mm, 80.);
        let lower = job.limited_step([10., 10., 11.5, 9.], base, [-6., -1., 0., 0.], 0.3);
        assert!(lower.iter().zip(base).all(|(x, b)| *x >= b));
    }
}
