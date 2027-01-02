//! Совместное уточнение по прочности. Все шаги относятся к одному сечению.
use super::*;
mod active;
use std::array::from_fn;
type Matrix = [State; 4];
fn dot(a: Areas, b: Areas) -> f64 {
    (0..4).map(|i| a[i] * b[i]).sum()
}
fn sum(a: Areas) -> f64 {
    a.iter().sum()
}

// Минимизация суммы площадей с квадратичным штрафом за длину шага.
// Проекция на пересечение линеаризованных ограничений методом Хилдрета.
#[derive(Default)]
pub(super) struct Cuts(Vec<(Areas, f64, f64)>);
impl Cuts {
    pub(super) fn add(&mut self, g: Areas, slack: f64) {
        let n = dot(g, g).sqrt();
        if n > 1e-13 && n.is_finite() {
            self.0.push((g.map(|x| x / n), slack / n, 0.));
        }
    }
    fn add_bounds(&mut self, lo: Areas, hi: Areas) {
        for j in 0..4 {
            let mut u = [0.; 4];
            u[j] = 1.;
            self.add(u, hi[j]);
            u[j] = -1.;
            self.add(u, -lo[j]);
        }
    }
    pub(super) fn step(&mut self, scale: f64, lo: Areas, hi: Areas) -> Areas {
        self.add_bounds(lo, hi);
        let mut p = [-scale; 4];
        for _ in 0..100 {
            let mut change = 0_f64;
            for (g, b, l) in &mut self.0 {
                let v = (dot(*g, p) - *b).max(-*l);
                *l += v;
                change = change.max(v.abs());
                for j in 0..4 {
                    p[j] -= v * g[j];
                }
            }
            if change < 1e-7 * scale {
                break;
            }
        }
        from_fn(|j| p[j].clamp(lo[j], hi[j]))
    }
}
#[derive(Clone, Copy)]
struct Case {
    i: usize,
    k: usize,
    q: State,
}
pub(super) struct Refinement {
    cases: Vec<Case>,
    last_trial_sum: f64,
}

impl Refinement {
    // Порог относится только к экономии площади (см²/м).
    // Допуски проверок прочности и трещин остаются прежними.
    pub(super) fn needed(&self, accepted: Areas, failed: bool) -> bool {
        const GAP: f64 = 0.05;
        failed || sum(accepted) - self.last_trial_sum > GAP
    }
}

// Решение проекции на границе может отличаться от неё на несколько ulp.
// Не превращаем эту погрешность в добавку площади на минимуме и стыке рядов.
fn interior_step(p: f64, lo: f64, hi: f64) -> f64 {
    if p - lo <= Cuts::TOL || hi - p <= Cuts::TOL {
        if p - lo <= hi - p {
            lo
        } else {
            hi
        }
    } else {
        (p + 1e-4).min(hi)
    }
}

fn stage(k: usize) -> Stage {
    if k.is_multiple_of(2) {
        Stage::Design
    } else {
        Stage::Sustained
    }
}
fn face(q: State, t: f64) -> [f64; 3] {
    from_fn(|j| -(q[j] + t * q[j + 3]))
}
fn compression(q: State, t: f64) -> (f64, f64) {
    let [x, y, g] = face(q, t);
    ((x + y + (x - y).hypot(g)) * 0.5, g.atan2(x - y) * 0.5)
}
fn strain(q: State, t: f64, angle: f64) -> f64 {
    let [x, y, g] = face(q, t);
    let (s, c) = angle.sin_cos();
    x * c * c + y * s * s + g * s * c
}
fn plane(cuts: &mut Cuts, q: State, dq: Matrix, t: f64, angle: f64) {
    let e = strain(q, t, angle);
    if e <= 0. {
        return;
    }
    let opposite = strain(q, -t, angle);
    let g = from_fn(|j| strain(dq[j], t, angle));
    cuts.add(g, 3.49998 - e);
    if opposite > 0. && e >= 1.8 {
        // На границе полного сжатия e(e−3,5)+1,5 e' = 0.
        let grad = from_fn(|j| (2. * e - 3.5) * g[j] + 1.5 * strain(dq[j], -t, angle));
        cuts.add(grad, e * (3.5 - e) - 1.5 * opposite - 0.00006);
    }
}
fn constraints(s: &Section, c: Case, dq: Matrix, cuts: &mut Cuts) {
    let q = c.q;
    for t in [-1., 1.] {
        let (_, angle) = compression(q, t);
        plane(cuts, q, dq, t, angle);
    }
    // Для полностью сжатого направления критическая ось может отличаться
    // от главных осей обеих граней. Уточняем направление на луче деформаций.
    if [-1., 1.].iter().all(|&t| compression(q, t).0 > 0.)
        && [-1., 1.].iter().any(|&t| compression(q, t).0 > 1.65)
    {
        let mut l = 0.;
        let mut h = 1.5;
        let mut hit = None;
        for _ in 0..28 {
            let u = 0.5 * (l + h);
            if let Some(p) = limit::boundary(q.map(|v| v * u), false) {
                hit = Some(p);
                h = u;
            } else {
                l = u;
            }
        }
        if let Some((ang, t)) = hit {
            plane(cuts, q, dq, t as f64, ang);
        }
    }
    for r in &s.rows {
        let eps = r.strain(q);
        let g = from_fn(|j| r.strain(dq[j]));
        cuts.add(g, 24.99999 - eps);
        cuts.add(g.map(|x| -x), 24.99999 + eps);
    }
}
impl Search<'_> {
    // Градиент усиленного My. D = Db + Ds (1 − Db/Dref).
    fn wall_grad(&self, a: Areas, i: usize, k: usize) -> Option<Areas> {
        let mut v = [0.; 4];
        let Some(wall) = &self.wall else {
            return Some(v);
        };
        if let Some(w) = wall.effects(i, a).ok()?[k] {
            let h = self.shell.thickness_mm / 1000.;
            let s = self.shell.settings;
            let ds = [s.asby, s.asty].map(|d| 14000. * (h / 2. - d / 1000.).powi(2));
            let ref_d = 140000000. * h.powi(3) / 12.;
            let factor = (ref_d - w.d_kn_m2) / (ref_d - a[2] * ds[0] - a[3] * ds[1]);
            for j in 2..4 {
                v[j] = -w.my_kn_m_per_m * (w.eta - 1.) * factor * ds[j - 2] / w.d_kn_m2;
            }
        }
        Some(v)
    }
    fn sensitivity(&self, s: &Section, c: Case, a: Areas, right: [bool; 4]) -> Option<Matrix> {
        let st = stage(c.k);
        let jac = s.derivatives(c.q, st);
        let wm = self.wall_grad(a, c.i, c.k)?;
        let mut out = [[0.; 6]; 4];
        for j in 0..4 {
            let (idx, r) = s
                .rows
                .iter()
                .enumerate()
                .rev()
                .find(|(_, r)| r.group == j)?;
            let mut b = jac.bars[idx];
            if let Some(n) = self.limits[j].get(r.index + 1).filter(|_| right[j]) {
                let t = (1. - 2. * n.cover_mm / s.h) * if j.is_multiple_of(2) { -1. } else { 1. };
                let bar = Row { t, ..*r };
                let m = s.material(st);
                let mut df = crate::layered::subtract(c.q, t, s.vector(idx), m).map(|x| -x);
                df[bar.axis()] += bar.stress(c.q, m);
                b = from_fn(|u| 0.1 * df[u % 3] * if u < 3 { 1. } else { -s.h * t / 2000. });
            }
            b[4] -= wm[j];
            out[j] = solver::linear(jac.state, b.map(|x| -x))?;
        }
        Some(out)
    }
    // Те же ограничения по деформациям, что и у совместного поиска ПС1.
    pub(super) fn include_strength(
        &self,
        s: &Section,
        a: Areas,
        ids: &[usize],
        cuts: &mut Cuts,
    ) -> Option<()> {
        let cases = self.candidates(s, a, ids, 0.65);
        if cases.is_empty() {
            return None;
        }
        let at = self.bounds(a).2;
        for c in cases {
            let dq = self.sensitivity(s, c, a, at)?;
            constraints(s, c, dq, cuts);
        }
        Some(())
    }

    fn candidates(&self, s: &Section, a: Areas, active: &[usize], fraction: f64) -> Vec<Case> {
        let mut top = [(0., None); 6];
        for &i in active {
            let Ok(loads) = self.corrected(i, a) else {
                continue;
            };
            for (k, (f, _)) in loads.into_iter().enumerate() {
                if zero(f) {
                    continue;
                }
                let Ok(StrengthReport::Equilibrium(sol)) = s.strength_report(f, k % 2 == 1) else {
                    continue;
                };
                let q = sol.q;
                let mut score = [0_f64; 6];
                for r in &s.rows {
                    score[r.group] = score[r.group].max(r.strain(q).abs() / 2.);
                }
                for (u, t) in [-1., 1.].into_iter().enumerate() {
                    score[4 + u] = compression(q, t).0 / 3.5;
                }
                for j in 0..6 {
                    if score[j] > top[j].0 {
                        top[j] = (score[j], Some(Case { i, k, q }));
                    }
                }
            }
        }
        let mut result = Vec::new();
        let max = top.iter().map(|t| t.0).fold(0., f64::max);
        for (r, c) in top {
            if let Some(c) = c.filter(|c| {
                r >= fraction * max && !result.iter().any(|x: &Case| x.i == c.i && x.k == c.k)
            }) {
                result.push(c);
            }
        }
        result
    }
    // Ограничиваем один шаг ближайшим стыком рядов. На стыке выбираем
    // одностороннюю производную по знаку пробного приращения.
    pub(super) fn bounds(&self, a: Areas) -> (Areas, Areas, [bool; 4]) {
        let mut lo = from_fn(|j| self.min[j] - a[j]);
        let mut hi = from_fn(|j| self.max[j] - a[j]);
        let mut at = [false; 4];
        for j in 0..4 {
            let mut end = 0.;
            for r in &self.limits[j] {
                end += r.area_cm2;
                let x = end - a[j];
                if x < -1e-9 {
                    lo[j] = lo[j].max(x);
                } else if x > 1e-9 {
                    hi[j] = hi[j].min(x);
                    break;
                } else {
                    at[j] = true;
                }
            }
        }
        (lo, hi, at)
    }
    fn move_areas(&self, a: Areas, p: Areas) -> Areas {
        from_fn(|j| {
            let x = (a[j] + p[j]).clamp(self.min[j], self.max[j]);
            let mut cap = 0.;
            for r in &self.limits[j] {
                cap += r.area_cm2;
                if (x - cap).abs() < 1e-9 && cap <= self.max[j] && cap >= self.min[j] {
                    return cap;
                }
            }
            x
        })
    }
    // Повторная попытка из допустимой точки. Касательные из неудачных
    // проб сохраняем в координатах приращений относительно лучшей точки.
    // Это локальная аппроксимация. Допустимость решает только НДМ.
    fn redistribute(
        &self,
        base: Areas,
        mut cases: Vec<Case>,
        incumbent: Areas,
        retry: bool,
    ) -> Vec<Areas> {
        let mut feasible = Vec::new();
        // Линеаризацию сохраняем и в недопустимой точке. Для следующего
        // решения НДМ в резервном поиске начинаем с раскладки best.
        let mut accepted_cases = retry.then(|| cases.clone());
        let mut outside = false;
        let scale = sum(base) * 0.12;
        let mut radius = scale;
        let mut a = base;
        let mut best = base;
        let mut planes = Cuts::default();
        // При повторном уменьшении радиуса состояние то же самое.
        // Производные и ограничения для него собираем один раз.
        let mut refresh = true;
        for _ in 0..48 {
            let (lo, hi, _) = self.bounds(best);
            if refresh {
                let Ok(s) = self.section(a) else { break };
                let at = self.bounds(a).2;
                let start = planes.0.len();
                for &c in &cases {
                    let Some(dq) = self.sensitivity(&s, c, a, at) else {
                        return feasible;
                    };
                    constraints(&s, c, dq, &mut planes);
                }
                // Линеаризация в пробной точке не должна отсечь уже
                // подтверждённое решение, даже при смене ветви диаграммы.
                let offset = from_fn(|j| a[j] - best[j]);
                for (g, b, _) in &mut planes.0[start..] {
                    *b = (*b + dot(*g, offset)).max(0.);
                }
            }
            // Внутри текущего радиуса недостижимые границы не участвуют
            // в проекции. Сами касательные сохраняем и при сужении поиска.
            let low = lo.map(|x| x.max(-radius));
            let high = hi.map(|x| x.min(radius));
            let mut model = Cuts(
                planes
                    .0
                    .iter()
                    .copied()
                    .filter(|(g, b, _)| {
                        (0..4)
                            .map(|j| g[j] * if g[j] > 0. { high[j] } else { low[j] })
                            .sum::<f64>()
                            > *b
                    })
                    .collect(),
            );
            let Some(p) = model.active_step(scale, low, high) else {
                break;
            };
            // Уводим внутреннюю пробу чуть вглубь области по площади
            // (см²/м). На границе ряда и на минимуме сохраняем точное значение.
            // При единственном активном состоянии второго прохода может
            // не быть. Ту же поправку применяем уже на первом проходе.
            // Прохождение решает только проверка при исходных усилиях.
            let p = if retry || cases.len() == 1 {
                from_fn(|j| interior_step(p[j], lo[j], hi[j]))
            } else {
                p
            };
            let b = self.move_areas(best, p);
            let p = if retry || cases.len() == 1 {
                from_fn(|j| b[j] - best[j])
            } else {
                p
            };
            // Не тратим ещё одно решение НДМ на практически тот же шаг.
            if sum(b) >= sum(best) - 1e-4 || (0..4).all(|j| (b[j] - a[j]).abs() < 1e-7) {
                break;
            }
            // Малое перемещение от недопустимой точки может дать первую
            // допустимую опору для продолжения спуска. Пока такого шага
            // нет, сравниваем с best, не прерывая уточнение у границы.
            if !outside && sum(b) >= sum(incumbent) && (0..4).all(|j| (b[j] - a[j]).abs() < 0.015) {
                break;
            }
            let mut next = accepted_cases.as_ref().unwrap_or(&cases).clone();
            // В первом проходе повтор нужен, когда уточняем границу
            // единственного состояния из недопустимой точки.
            let recover = retry || (outside && cases.len() == 1);
            let Some(ok) = self.trial_cases(b, &mut next, recover, true) else {
                radius *= 0.5;
                if radius < 1e-4 {
                    break;
                }
                refresh = false;
                continue;
            };
            refresh = true;
            a = b;
            cases = next;
            outside = !ok;
            if ok {
                // На стыке рядов меняется производная по площади.
                let edge = self.bounds(b).2;
                let old_edge = self.bounds(best).2;
                if (0..4).any(|j| edge[j] != old_edge[j] && self.limits[j].len() > 1) {
                    planes.0.clear();
                } else {
                    for (g, slack, _) in &mut planes.0 {
                        *slack = (*slack - dot(*g, p)).max(0.);
                    }
                }
                best = b;
                if let Some(saved) = &mut accepted_cases {
                    saved.clone_from(&cases);
                }
                feasible.push(b);
                radius = (radius * 1.5).min(scale);
            }
        }
        feasible
    }

    fn trial_cases(
        &self,
        a: Areas,
        cases: &mut [Case],
        recover: bool,
        refine: bool,
    ) -> Option<bool> {
        let sec = self.section(a).ok()?;
        let mut ok = true;
        for c in cases {
            let loads = self.corrected(c.i, a).ok()?;
            let goal = sec.target(loads[c.k].0).ok()?;
            let m = sec.material(stage(c.k));
            // В резервном перераспределении Scalar один сорванный тёплый
            // старт меняет радиус поиска и всю историю возврата по РСУ.
            // Один холодный старт для того же состояния и исходного допуска.
            let cold_retry = refine
                && self.demands.len() > 1
                && crate::layered::MODE.get() == crate::layered::Displacement::Scalar;
            let sol = sec.joint_equilibrium(goal, m, c.q, recover, cold_retry)?;
            c.q = sol.q;
            ok &= sol.passed();
        }
        Some(ok)
    }

    pub(super) fn joint_strength(
        &self,
        base: Areas,
        active: &[usize],
        all: &[usize],
        retry: bool,
    ) -> (Areas, Option<Refinement>) {
        if sum(base) - sum(self.min) < 0.015 || active.is_empty() {
            return (base, None);
        }
        let Ok(start) = self.section(base) else {
            return (base, None);
        };
        // Оставляем лидера каждой группы. При перераспределении он
        // может стать определяющим, даже если исходный максимум был выше.
        let mut cases = self.candidates(&start, base, active, if retry { 0. } else { 0.65 });
        if cases.is_empty() {
            return (base, None);
        }
        let initial = cases.clone();
        let mut last_trial_sum = sum(base);
        let mut accepted = base;
        let mut a = base;
        let scale = sum(base) * 0.12;
        let mut radius = scale;
        let mut best = base;
        let mut end = false;
        let mut failures = 0;
        for it in 0..28 {
            if !end {
                let Ok(s) = self.section(a) else {
                    break;
                };
                let (lo, hi, at) = self.bounds(a);
                let mut right = [false; 4];
                let mut p = [0.; 4];
                for side in 0..2 {
                    let mut cuts = Cuts(Vec::new());
                    for &c in &cases {
                        let Some(dq) = self.sensitivity(&s, c, a, right) else {
                            end = true;
                            break;
                        };
                        constraints(&s, c, dq, &mut cuts);
                    }
                    if end {
                        break;
                    }
                    p = cuts.step(
                        radius,
                        lo.map(|x| x.max(-radius)),
                        hi.map(|x| x.min(radius)),
                    );
                    if side == 1 {
                        break;
                    }
                    right = from_fn(|j| at[j] && p[j] > 1e-8);
                    if !right.contains(&true) {
                        break;
                    }
                }
                let b = self.move_areas(a, p);
                last_trial_sum = sum(b);
                if dot(p, p).sqrt() < 0.00005 || sum(b) > sum(base) * 1.02 {
                    end = true;
                }
                if !end {
                    let mut next = cases.clone();
                    if let Some(ok) = self.trial_cases(b, &mut next, false, false) {
                        if ok && sum(b) < sum(best) {
                            best = b;
                        }
                        if sum(b) > sum(a) && sum(a) > sum(best) {
                            radius *= 0.58;
                        }
                        a = b;
                        cases = next;
                    } else {
                        radius *= 0.28;
                        failures += 1;
                    }
                    end = radius < 0.0001 || failures >= 5;
                }
            }
            if end || it == 27 {
                if sum(best) >= sum(accepted) - 1e-6 {
                    break;
                }
                // Проверяем все РСУ без стартовых значений оптимизатора.
                let Err(i) = self.check_strength(best, all) else {
                    accepted = best;
                    break;
                };
                let Ok(sec) = self.section(best) else {
                    break;
                };
                let Ok(loads) = self.corrected(i, best) else {
                    break;
                };
                let mut extra = None;
                for (k, (f, _)) in loads.into_iter().enumerate() {
                    if !zero(f) && !sec.strength(f, k % 2 == 1).is_ok_and(|v| v.passed()) {
                        extra = Some(k);
                        break;
                    }
                }
                let Some(k) = extra else {
                    break;
                };
                if cases.iter().any(|c| c.i == i && c.k == k) {
                    break;
                }
                cases.push(Case { i, k, q: [0.; 6] });
                for c in &mut cases {
                    let Ok(loads) = self.corrected(c.i, base) else {
                        return (accepted, None);
                    };
                    let Ok(r) = start.strength(loads[c.k].0, c.k % 2 == 1) else {
                        return (accepted, None);
                    };
                    c.q = r.q;
                }
                // Сохраняем последнюю пробу, отклонённую другим сочетанием.
                // Если бюджет итераций исчерпан, новой пробы уже не будет.
                a = base;
                best = base;
                radius = scale;
                end = false;
                failures = 0;
            }
        }
        // Для решения на нижней границе перераспределять нечего.
        if sum(accepted) - sum(self.min) < 0.015 {
            return (accepted, None);
        }
        (
            accepted,
            Some(Refinement {
                cases: initial,
                last_trial_sum,
            }),
        )
    }

    // Неудача добора по трещинам тоже повод проверить другой вариант ПС1.
    pub(super) fn refine_if_needed(
        &self,
        base: Areas,
        accepted: Areas,
        all: &[usize],
        search: Refinement,
        failed: bool,
        retry: bool,
    ) -> Option<Areas> {
        if !search.needed(accepted, failed) {
            return None;
        }
        // Сумма уменьшается вдоль истории. Проверяем наиболее экономичный
        // вариант, затем ищем возврат по нарушенному РСУ. Каждую выдаваемую
        // раскладку обязательно проверяем по всей огибающей.
        let history = self.redistribute(base, search.cases, accepted, retry);
        let first = history.partition_point(|a| sum(*a) >= sum(accepted) - 1e-4);
        let history = &history[first..];
        let mut end = history.len().checked_sub(1)?;
        for attempt in 1..=3 {
            let a = history[end];
            match self.check_strength(a, all) {
                Ok(()) => return Some(a),
                Err(_) if attempt == 3 => break,
                Err(i) => {
                    end = earlier_trial(end, |j| self.check_strength(history[j], &[i]).is_ok())?;
                }
            }
        }
        None
    }
}
// end уже отвергнут. Идём назад с удвоением расстояния, затем делим
// найденный интервал пополам. По отдельному РСУ допустимость может быть
// немонотонной, поэтому это эвристика поиска, а не доказательство минимума.
// Возвращаем только фактически проверенный индекс.
fn earlier_trial(end: usize, mut passes: impl FnMut(usize) -> bool) -> Option<usize> {
    let mut bad = end;
    let mut distance = 1;
    while bad > 0 {
        let mut good = end.saturating_sub(distance);
        if passes(good) {
            while bad - good > 1 {
                let mid = good + (bad - good) / 2;
                if passes(mid) {
                    good = mid;
                } else {
                    bad = mid;
                }
            }
            return Some(good);
        }
        bad = good;
        distance = distance.saturating_mul(2);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn return_finds_boundary_without_repeating_probes() {
        for end in 0..=48 {
            for n in 0..=end {
                let mut seen = [false; 48];
                let found = earlier_trial(end, |j| {
                    assert!(j < end && !seen[j]);
                    seen[j] = true;
                    j < n
                });
                assert_eq!(found, n.checked_sub(1));
                assert!(seen.iter().filter(|v| **v).count() <= 11);
            }
        }
        let found = earlier_trial(17, |j| matches!(j, 1 | 3 | 9 | 11));
        assert!(matches!(found, Some(1 | 3 | 9 | 11)));
    }

    #[test]
    fn projection_keeps_minimum_and_layer_boundary() {
        let cap = std::f64::consts::PI * 6.4;
        for lo in [0., cap - 20.174397213] {
            for shift in [0., f64::EPSILON, 1e-12] {
                assert_eq!(interior_step(lo + shift, lo, 2.), lo);
                assert_eq!(interior_step(2. - shift, lo, 2.), 2.);
            }
            assert_eq!(interior_step(0.5, lo, 2.), 0.5001);
        }
    }

    #[test]
    fn refinement_uses_unconfirmed_reduction_and_keeps_failure_fallback() {
        let search = Refinement {
            cases: vec![],
            last_trial_sum: 40.,
        };
        // Не сравниваем с начальной раскладкой: часть экономии уже подтверждена.
        assert!(!search.needed([10.; 4], false));
        assert!(!search.needed([10.01; 4], false));
        assert!(search.needed([10.02; 4], false));
        assert!(search.needed([10.; 4], true));
    }

    #[test]
    fn restart_requires_competing_cases_and_unresolved_reduction() {
        let limits = from_fn(|_| vec![row(100., 40.)]);
        let job = Search {
            shell: Shell::plate(300., Settings::default()),
            wall: None,
            demands: &[],
            limits: &limits,
            min: [3.; 4],
            max: [100.; 4],
            bg: [None; 4],
        };
        let mut first = Design {
            warnings: vec![],
            strength: job.layout(job.min),
            rows: job.layout(job.min),
            long_mm: 0.,
            short_mm: 0.,
            critical: None,
            iterations: 1,
        };
        assert!(!job.needs_restart(2, Some(&first), true));
        first.rows = job.layout([4., 3., 3., 3.]);
        // Один лишь добор ПС2 не служит признаком плохой оптимизации ПС1.
        assert!(!job.needs_restart(2, Some(&first), false));
        first.strength = first.rows.clone();
        assert!(!job.needs_restart(1, Some(&first), true));
        assert!(!job.needs_restart(2, Some(&first), false));
        assert!(job.needs_restart(2, Some(&first), true));
        // Отказ основной ветви не должен лишать нас доступного резерва.
        assert!(job.needs_restart(2, None, false));
    }

    fn row(area_cm2: f64, cover_mm: f64) -> BarRow {
        BarRow {
            cover_mm,
            area_cm2,
            diameter_mm: Some(20.),
        }
    }
    fn demand(f: Load) -> Demand {
        Demand {
            id: 1,
            design: f,
            design_long: Load::default(),
            normative: Load::default(),
            normative_long: Load::default(),
        }
    }
    #[test]
    fn prepared_wall_matches_strip_for_each_sign_and_duration() {
        let shell = Shell::wall(
            300.,
            Settings {
                wall_height: true,
                wall_height_mm: Some(4250.),
                asby: 70.,
                asty: 62.,
                concrete: 5,
                ..Default::default()
            },
            4.25,
            3.4,
        );
        let mut d = demand(Load {
            n: [-500., -2700., 100.],
            m: [3., 0., 1.],
        });
        d.design_long = Load {
            n: [0., -1800., 0.],
            m: [0., 0., 0.],
        };
        let demands = [
            d,
            Demand {
                id: 2,
                design: Load {
                    m: [3., -140., 1.],
                    ..d.design
                },
                ..d
            },
        ];
        let limits = from_fn(|j| vec![row(100., [45., 45., 70., 62.][j])]);
        let job = Search {
            wall: crate::wall::Prepared::new(&shell, &demands).unwrap(),
            shell,
            demands: &demands,
            limits: &limits,
            min: [3.; 4],
            max: [100.; 4],
            bg: [None; 4],
        };
        for a in [[12., 8., 14., 21.], [12., 8., 5., 4.], [12., 8., 14., 21.]] {
            for (i, d) in demands.iter().enumerate() {
                let v = shell.strip(*d, a, std::f64::consts::FRAC_PI_2).unwrap();
                let out = job.corrected(i, a).unwrap();
                for (k, y) in [
                    Some(v.design),
                    Some(v.design_long),
                    v.design_reverse,
                    v.design_long_reverse,
                ]
                .iter()
                .enumerate()
                {
                    assert!((out[k].0.m[1] - y.map_or(0., |p| p[1])).abs() < 1e-10);
                }
            }
        }
        assert!(job.check_strength([0.; 4], &[]).is_ok());
    }
    #[test]
    fn moment_and_deformation_gradients_of_wall() {
        let shell = Shell::wall(
            300.,
            Settings {
                wall_height: true,
                wall_height_mm: Some(4250.),
                asby: 70.,
                asty: 62.,
                concrete: 5,
                ..Default::default()
            },
            4.25,
            3.4,
        );
        let a = [12., 8., 14., 21.];
        let limits = from_fn(|j| vec![row(100., [45., 45., 70., 62.][j])]);
        let demands = [demand(Load {
            n: [-500., -2700., 100.],
            m: [3., 40., 1.],
        })];
        let job = Search {
            wall: crate::wall::Prepared::new(&shell, &demands).unwrap(),
            shell,
            demands: &demands,
            limits: &limits,
            min: [3.; 4],
            max: [100.; 4],
            bg: [None; 4],
        };
        let f = |v: Areas| job.corrected(0, v).unwrap()[0].0;
        let q = |v: Areas| job.section(v).unwrap().strength(f(v), false).unwrap().q;
        let sec = job.section(a).unwrap();
        let grad = job.wall_grad(a, 0, 0).unwrap();
        assert!(grad[2] < 0. && grad[3] < 0.);
        let dq = job
            .sensitivity(
                &sec,
                Case {
                    i: 0,
                    k: 0,
                    q: q(a),
                },
                a,
                [false; 4],
            )
            .unwrap();
        for j in 0..4 {
            let mut hi = a;
            let mut lo = a;
            let h = 0.001;
            hi[j] += h;
            lo[j] -= h;
            assert!((grad[j] - (f(hi).m[1] - f(lo).m[1]) / (2. * h)).abs() < 1e-8);
            for (k, &v) in dq[j].iter().enumerate() {
                assert!((v - (q(hi)[k] - q(lo)[k]) / (2. * h)).abs() < 1e-7);
            }
        }
    }
    #[test]
    fn derivative_switches_at_capacity() {
        let shell = Shell::plate(
            300.,
            Settings {
                concrete: 5,
                ..Default::default()
            },
        );
        let a = [12., 8., 14., 21.];
        let limits = from_fn(|_| vec![row(12., 35.), row(88., 91.)]);
        let f = Load {
            n: [-1100., -1800., 100.],
            m: [5., 10., 0.],
        };
        let demands = [demand(f)];
        let job = Search {
            wall: crate::wall::Prepared::new(&shell, &demands).unwrap(),
            shell,
            demands: &demands,
            limits: &limits,
            min: [3.; 4],
            max: [100.; 4],
            bg: [None; 4],
        };
        let q = |v: Areas| job.section(v).unwrap().strength(f, false).unwrap().q;
        let sec = job.section(a).unwrap();
        let c = Case {
            i: 0,
            k: 0,
            q: q(a),
        };
        let (lo, hi, at) = job.bounds(a);
        assert!(at[0] && lo[2] == -2. && hi[1] == 4.);
        for d in [-1., 1.] {
            let dq = job
                .sensitivity(&sec, c, a, [d > 0., false, false, false])
                .unwrap();
            let h = d * 0.0001;
            let mut x = a;
            x[0] += h;
            let qp = q(x);
            for k in 0..6 {
                assert!((dq[0][k] - (qp[k] - c.q[k]) / h).abs() < 2e-7);
            }
        }
    }
    #[test]
    fn joint_redistribution_is_verified() {
        let sh = Shell::plate(
            1100.,
            Settings {
                concrete: 5,
                steel: 0,
                maximum_percent: Some(10.),
                minimum_percent: 0.115,
                ..Default::default()
            },
        );
        let lim = from_fn(|j| {
            vec![
                row([77., 62., 77., 62.][j], [56., 72., 88., 44.][j]),
                row(400., [122., 128., 158., 100.][j]),
            ]
        });
        let mut d = demand(Load {
            n: [-1422., -502., 475.],
            m: [-1266., 1902., -2538.],
        });
        d.design_long = Load {
            n: d.design.n.map(|x| x * 0.7),
            m: d.design.m.map(|x| x * 0.7),
        };
        let mut other = d;
        other.id = 2;
        other.design = d.design_long;
        let ds = [d, other];
        let after = design(sh, &ds, &lim, [None; 4]).unwrap();
        assert!(after.strength.iter().any(|g| g.len() > 1));
        for rows in [&after.strength, &after.rows] {
            let s = Section::new(&sh, rows).unwrap();
            for v in ds {
                assert!(s.check(v).unwrap().passed());
            }
        }
    }
}
