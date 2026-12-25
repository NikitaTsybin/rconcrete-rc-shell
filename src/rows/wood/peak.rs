//! Per-action peaks ranked by strain.
mod angle;
impl Shell {
    pub(crate) fn refined_strength_failure(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
    ) -> Result<Option<Direction>, String> {
        let (g, raw) = prepare(self, rows, demands)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        Ok(confirm(&g, &cases, rows))
    }

    /// Integer angles and principal directions, including both wall eccentricities.
    pub fn integer_strength_failure(
        &self,
        demands: &[Demand],
        rows: &RowLayout,
    ) -> Result<Option<Direction>, String> {
        let (g, raw) = prepare(self, rows, demands)?;
        let (cases, _) = actions(&g, &raw, rows)?;
        let angles: Vec<_> = (0..180).map(|a| (a as f64).to_radians()).collect();
        Ok(strength(&g, &cases, rows, &angles))
    }
}
use super::*;

// Only for sizing. Keep each action's candidate angles separate.
// Previous maxima are seeds, not a substitute for sampling the whole circle.
#[derive(Default)]
pub(crate) struct Tracker {
    defer: bool,
    hints: std::collections::BTreeMap<(u64, Duration, usize), usize>,
    seen: Vec<(RowLayout, Stage)>,
}
enum Stage {
    Coarse(Vec<(State, Vec<usize>)>),
    Failed(Direction),
    Final(Option<Direction>),
}
impl Tracker {
    pub(crate) fn new(early: bool) -> Self {
        Self {
            defer: !early,
            ..Self::default()
        }
    }
    pub(crate) fn check(
        &mut self,
        shell: &Shell,
        d: &[Demand],
        rows: &RowLayout,
        finish: bool,
    ) -> Result<Option<Direction>, String> {
        let idx = if let Some(i) = self.seen.iter().position(|(r, _)| r == rows) {
            i
        } else {
            let (g, raw) = prepare(shell, rows, d)?;
            let (cases, _) = actions(&g, &raw, rows)?;
            let stage = self.survey(&g, &cases, rows);
            self.seen.push((rows.clone(), stage));
            self.seen.len() - 1
        };
        match &self.seen[idx].1 {
            Stage::Failed(f) => Ok(Some(*f)),
            Stage::Final(result) => Ok(*result),
            Stage::Coarse(_) if !finish => Ok(None),
            Stage::Coarse(pending) => {
                let (g, _) = prepare(shell, rows, d)?;
                let result = refine(&g, rows, pending);
                self.seen[idx].1 = Stage::Final(result);
                Ok(result)
            }
        }
    }
    fn survey(&mut self, g: &Group, cases: &[Combined], rows: &RowLayout) -> Stage {
        let mut grid = SearchGrid {
            early: !self.defer,
            g,
            rows,
            strips: (0..180).map(|_| None).collect(),
        };
        let mut pending = Vec::new();
        let mut variants = std::collections::BTreeMap::new();
        for s in states(cases) {
            // При чисто мембранном воздействии возможен переход через N = 0
            // без пика деформаций. Сохраняем исходную сетку для этого РСУ.
            if s.f.m == [0.; 3] {
                let mut rank = [0.; 180];
                for (j, score) in rank.iter_mut().enumerate() {
                    match grid.probe(s, j, true) {
                        Err(_) => {
                            return Stage::Failed(Direction {
                                combination: s.id,
                                angle_rad: (j as f64).to_radians(),
                            })
                        }
                        Ok(v) => *score = v.unwrap_or(f64::INFINITY),
                    }
                }
                let centers = (0..180)
                    .filter(|&j| {
                        let (l, v, r) = (rank[(j + 179) % 180], rank[j], rank[(j + 1) % 180]);
                        !v.is_finite() || (v >= l && v >= r && (v > l || v > r))
                    })
                    .collect();
                pending.push((s, centers));
                continue;
            }
            let slot = variants.entry((s.id, s.duration)).or_insert(0usize);
            let key = (s.id, s.duration, *slot);
            *slot += 1;
            let mut centers = Vec::new();
            match grid.locate(s, self.hints.get(&key).copied(), Some(&mut centers)) {
                Err(j) => {
                    self.hints.insert(key, j);
                    return Stage::Failed(Direction {
                        combination: s.id,
                        angle_rad: (j as f64).to_radians(),
                    });
                }
                Ok(j) => {
                    self.hints.insert(key, j);
                }
            }
            pending.push((s, centers));
        }
        Stage::Coarse(pending)
    }
}
fn refine(g: &Group, rows: &RowLayout, pending: &[(State, Vec<usize>)]) -> Option<Direction> {
    for (s, centers) in pending {
        let trial = |a: f64| {
            let strip = StripRows::new(rows, g.h, a);
            let mut q = strip.section(g, false);
            s.duration.apply(&mut q, g.settings.concrete_factors);
            q.row_equilibrium(s.f.angle(a), &strip.bars, false, None)
                .is_none()
        };
        for a in s.f.principal_angles() {
            if trial(a) {
                return Some(Direction {
                    combination: s.id,
                    angle_rad: a,
                });
            }
        }
        let mut used = [false; 1800];
        for &j in centers {
            match angle::refine_at(g, rows, *s, j) {
                Ok(true) => continue,
                Err(dir) => return Some(dir),
                Ok(false) => {}
            }
            for k in 1..=9 {
                for n in [(j * 10 + k) % 1800, (j * 10 + 1800 - k) % 1800] {
                    if std::mem::replace(&mut used[n], true) {
                        continue;
                    }
                    let a = (n as f64 / 10.).to_radians();
                    if trial(a) {
                        return Some(Direction {
                            combination: s.id,
                            angle_rad: a,
                        });
                    }
                }
            }
        }
    }
    None
}
pub(super) fn confirm_trial(
    early: bool,
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
) -> Option<Direction> {
    match Tracker::new(early).survey(g, cases, rows) {
        Stage::Coarse(v) => refine(g, rows, &v),
        Stage::Failed(f) => Some(f),
        Stage::Final(result) => result,
    }
}
// Verify the principal directions and the full degree grid first. A narrow
// failure may lie strictly between two valid integer angles. Refine both
// sides of every local strain peak, independently for each load state.
pub(in crate::rows) fn confirm(
    g: &Group,
    cases: &[Combined],
    rows: &RowLayout,
) -> Option<Direction> {
    if let Some(f) = strength(g, cases, rows, &[]) {
        return Some(f);
    }
    let mut grid = SearchGrid {
        early: true,
        g,
        rows,
        strips: (0..180).map(|_| None).collect(),
    };
    for (id, f, duration) in nonzero_strength(cases) {
        let state = State { id, f, duration };
        let at = |deg: f64| Direction {
            combination: id,
            angle_rad: deg.to_radians(),
        };
        let mut rank = [0.; 180];
        for (j, score) in rank.iter_mut().enumerate() {
            match grid.probe(state, j, true) {
                Err(_) => return Some(at(j as f64)),
                Ok(v) => *score = v.unwrap_or(f64::INFINITY),
            }
        }
        for j in 0..180 {
            let (left, center, right) = (rank[(j + 179) % 180], rank[j], rank[(j + 1) % 180]);
            if center.is_finite()
                && (center < left || center < right || (center == left && center == right))
            {
                continue;
            }
            // Сохраняем порядок выдачи первого отказа на контрольной сетке.
            for step in -9..=9 {
                if step == 0 {
                    continue;
                }
                let dir = at((j as f64 + step as f64 / 10.).rem_euclid(180.));
                let strip = StripRows::new(rows, g.h, dir.angle_rad);
                let mut sec = strip.section(g, false);
                duration.apply(&mut sec, g.settings.concrete_factors);
                if sec
                    .row_equilibrium(f.angle(dir.angle_rad), &strip.bars, false, None)
                    .is_none()
                {
                    return Some(dir);
                }
            }
            // Даже если все углы сетки прошли, проверяем максимум между ними.
            if center >= 0.98 {
                if let Err(dir) = angle::refine_at(g, rows, state, j) {
                    return Some(dir);
                }
            }
        }
    }
    None
}

fn peaks(v: &[f64; 180]) -> Vec<usize> {
    (0..180)
        .step_by(15)
        .filter(|&j| {
            let a = v[(j + 165) % 180];
            let b = v[j];
            let c = v[(j + 15) % 180];
            b >= a && b >= c && (b > a || b > c)
        })
        .collect()
}
// Rank the existing strain diagram. This is not a load multiplier.
// In full compression the limiting extreme strain depends on the ratio
// of the two edge strains, reproducing Section::beta at utilization 1.
fn strain_score(state: ndm::State, h: f64, bars: &[(f64, f64)]) -> Option<f64> {
    let t = state.k.abs() * h * 0.5;
    let low = state.e - t;
    let high = state.e + t;
    if !low.is_finite() || !high.is_finite() {
        return None;
    }
    let concrete = if low >= 0. {
        0.
    } else if high < 0. {
        -low / (0.0035 - 0.0015 * high / low)
    } else {
        -low / 0.0035
    };
    let mut u = concrete;
    for &(_, z) in bars {
        u = u.max((state.e + state.k * z).abs() / 0.025);
    }
    (u.is_finite() && u <= 1. + 1e-7).then_some(u)
}

struct SearchGrid<'a> {
    early: bool,
    g: &'a Group,
    rows: &'a RowLayout,
    strips: Vec<Option<(StripRows, ndm::Section)>>,
}
pub(crate) fn governing(
    shell: &Shell,
    d: &[Demand],
    rows: &RowLayout,
) -> Result<(u64, Option<f64>), String> {
    let (g, raw) = prepare(shell, rows, d)?;
    let (cases, _) = actions(&g, &raw, rows)?;
    let mut grid = SearchGrid {
        early: true,
        g: &g,
        rows,
        strips: (0..180).map(|_| None).collect(),
    };
    let mut result = (0, None);
    let mut worst = -1.;
    for action in states(&cases) {
        let j = grid
            .action(action, None)
            .map_err(|j| format!("Нет равновесия при {}°, сочетание {}", j, action.id))?;
        let rank = grid.probe(action, j, true).ok().flatten().unwrap_or(1.);
        if rank > worst {
            worst = rank;
            result = (action.id, Some((j as f64).to_radians()));
        }
    }
    Ok(result)
}
impl SearchGrid<'_> {
    fn probe(&mut self, s: State, j: usize, rank: bool) -> Result<Option<f64>, usize> {
        let state = self.equilibrium(s, j)?;
        Ok(if rank {
            strain_score(state, self.g.h, &self.strips[j].as_ref().unwrap().0.bars)
        } else {
            None
        })
    }
    fn equilibrium(&mut self, s: State, j: usize) -> Result<ndm::State, usize> {
        let a = (j as f64).to_radians();
        let (strip, sec) = self.strips[j].get_or_insert_with(|| {
            let strip = StripRows::new(self.rows, self.g.h, a);
            let section = strip.section(self.g, false);
            (strip, section)
        });
        let nm = s.f.angle(a);
        let mut section = *sec;
        s.duration
            .apply(&mut section, self.g.settings.concrete_factors);
        let state = section
            .row_equilibrium(nm, &strip.bars, false, None)
            .ok_or(j)?;
        Ok(state)
    }
    fn action(&mut self, s: State, last: Option<usize>) -> Result<usize, usize> {
        self.locate(s, last, None)
    }
    fn locate(
        &mut self,
        s: State,
        last: Option<usize>,
        targets: Option<&mut Vec<usize>>,
    ) -> Result<usize, usize> {
        let mut u = [-1.; 180];
        let mut fallback = false;
        let mut best = 0;
        let mut cache = [None; 180];
        let mut visit = |grid: &mut Self,
                         cache: &mut [Option<ndm::State>; 180],
                         j: usize,
                         values: &mut [f64; 180],
                         all: &mut bool|
         -> Result<(), usize> {
            if values[j] < 0. {
                let state = grid.equilibrium(s, j)?;
                cache[j] = Some(state);
                if let Some(value) =
                    strain_score(state, grid.g.h, &grid.strips[j].as_ref().unwrap().0.bars)
                {
                    values[j] = value;
                    if values[j] > values[best] {
                        best = j;
                    }
                } else {
                    *all = true;
                    values[j] = 0.;
                }
            }
            Ok(())
        };
        // A previous maximum is an extra probe. It never replaces a coarse point.
        if let Some(j) = last {
            visit(self, &mut cache, j, &mut u, &mut fallback)?;
        }
        for j in (0..180).step_by(15) {
            visit(self, &mut cache, j, &mut u, &mut fallback)?;
        }
        let mut candidates = peaks(&u);
        if candidates.is_empty() {
            fallback = true;
        }
        if self.early && !fallback {
            let mut left = vec![];
            for j in candidates {
                if !angle::bracket(self, s, j, &mut u, &mut cache)? {
                    left.push(j)
                }
            }
            candidates = left;
        }
        if let Some(centers) = targets {
            // Resolve every bracket, keeping secondary peaks as well.
            for j in candidates {
                for k in (3..=12).step_by(3) {
                    visit(self, &mut cache, (j + k) % 180, &mut u, &mut fallback)?;
                    visit(self, &mut cache, (j + 180 - k) % 180, &mut u, &mut fallback)?;
                }
            }
            for j in (0..180).step_by(3) {
                let (l, v, r) = (u[(j + 177) % 180], u[j], u[(j + 3) % 180]);
                if l >= 0. && r >= 0. && v >= l && v >= r && (v > l || v > r) {
                    for k in 1..=2 {
                        visit(self, &mut cache, (j + k) % 180, &mut u, &mut fallback)?;
                        visit(self, &mut cache, (j + 180 - k) % 180, &mut u, &mut fallback)?;
                    }
                }
            }
            if let Some(j) = last {
                for k in 1..=2 {
                    visit(self, &mut cache, (j + k) % 180, &mut u, &mut fallback)?;
                    visit(self, &mut cache, (j + 180 - k) % 180, &mut u, &mut fallback)?;
                }
            }
            if fallback {
                for j in 0..180 {
                    visit(self, &mut cache, j, &mut u, &mut fallback)?;
                }
            }
            for j in 0..180 {
                let (l, v, r) = (u[(j + 179) % 180], u[j], u[(j + 1) % 180]);
                if l >= 0. && r >= 0. && v >= l && v >= r && (v > l || v > r) {
                    centers.push(j);
                }
            }
            if self.early {
                for j in 0..180 {
                    if u[j] > u[best] {
                        best = j
                    }
                }
            }
            if !centers.contains(&best) {
                centers.push(best);
            }
            return Ok(best);
        }
        for j in candidates {
            let mut center = j;
            for step in [3, 1] {
                let radius = if step == 3 { 12 } else { 2 };
                let start = center;
                for d in (step..=radius).step_by(step) {
                    for k in [(start + d) % 180, (start + 180 - d) % 180] {
                        visit(self, &mut cache, k, &mut u, &mut fallback)?;
                        if u[k] > u[center] {
                            center = k;
                        }
                    }
                }
            }
        }
        if self.early {
            for j in 0..180 {
                if u[j] > u[best] {
                    best = j
                }
            }
        }
        // Degenerate capacity interval or unresolved plateau: no pruning.
        if fallback {
            for (j, &score) in u.iter().enumerate() {
                if score < 0. {
                    self.probe(s, j, false)?;
                }
            }
        }
        Ok(best)
    }
}

pub(super) fn check(
    g: &Group,
    rows: &RowLayout,
    data: &[State],
    early: bool,
    last: &mut [Option<usize>],
) -> Option<(usize, usize)> {
    let mut grid = SearchGrid {
        early,
        g,
        rows,
        strips: (0..180).map(|_| None).collect(),
    };
    for (i, &s) in data.iter().enumerate() {
        match grid.action(s, last[i]) {
            Ok(j) => last[i] = Some(j),
            Err(j) => {
                last[i] = Some(j);
                return Some((i, j));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn public_verification_checks_between_valid_integer_angles() {
        let s = Shell::plate(
            1100.,
            Settings {
                concrete: 5,
                steel: 0,
                asbx: 56.,
                astx: 72.,
                asby: 88.,
                asty: 44.,
                ..Default::default()
            },
        );
        let b = 4. * std::f64::consts::PI;
        let bars = s.single_rows([13.35, b, 28.38, b]);
        let d = [Demand {
            id: 17,
            design: Forces {
                n: [669.342108, 849.954123, -83.087136],
                m: [160.456407, 681.552368, -53.264819],
            },
            design_long: Forces::default(),
            normative: Forces::default(),
            normative_long: Forces::default(),
        }];
        assert!(s.integer_strength_failure(&d, &bars).unwrap().is_none());
        let mut tracker = Tracker::default();
        assert!(tracker.check(&s, &d, &bars, false).unwrap().is_none());
        let narrow = tracker.check(&s, &d, &bars, true).unwrap().unwrap();
        assert_eq!(narrow.combination, 17);
        assert!((134.0..135.0).contains(&narrow.angle_rad.to_degrees()));
        let stronger = s.single_rows([30., 30., 50., 30.]);
        assert!(!s.trial_direction(&d, &bars, narrow).unwrap());
        assert!(s.trial_direction(&d, &stronger, narrow).unwrap());
        assert!(tracker.check(&s, &d, &stronger, true).unwrap().is_none());
        assert_eq!(
            tracker
                .check(&s, &d, &bars, true)
                .unwrap()
                .unwrap()
                .angle_rad,
            narrow.angle_rad
        );
        assert_eq!(tracker.seen.len(), 2);
        let hit = s.check_rows(&d, &bars).unwrap().strength_failure.unwrap();
        assert_eq!(hit.combination, 17);
        assert!((134.0..135.0).contains(&hit.angle_rad.to_degrees()));
    }

    #[test]
    fn compression_limit_matches_ndm_for_both_sides() {
        let sec = ndm::Section {
            h: 500.,
            ab: 56.,
            at: 72.,
            rb: 17.,
            rt: 1.,
            eb: 30000.,
            rs: 435.,
            rsc: 400.,
        };
        for i in -50..=50 {
            let k = i as f64 * 0.0001 / (0.5 * sec.h);
            for f in [0.25, 0.5, 1.] {
                let state = ndm::State {
                    e: f * sec.beta(k),
                    k: f * k,
                    residual: 0.,
                };
                let u = strain_score(state, sec.h, &[(12., -194.), (16., 178.)]).unwrap();
                assert!((u - f).abs() < 1e-12);
            }
        }
    }
    #[test]
    fn tension_and_zero_use_actual_row_strains() {
        let rows = [(1., 15.), (3., -45.), (2., 40.)];
        let rank = |e, k| strain_score(ndm::State { e, k, residual: 0. }, 100., &rows);
        assert_eq!(rank(0., 0.), Some(0.));
        assert_eq!(rank(0.025, 0.), Some(1.));
        assert!((rank(0.01, 0.0001).unwrap() - 0.014 / 0.025).abs() < 1e-12);
        assert!((rank(0.01, -0.0001).unwrap() - 0.0145 / 0.025).abs() < 1e-12);
        assert_eq!(rank(f64::NAN, 0.), None);
    }
    #[test]
    fn peaks_wrap_around_and_include_flat_edges() {
        let mut v = [0.; 180];
        assert!(peaks(&v).is_empty());
        v[0] = 1.;
        v[165] = 1.;
        v[90] = 0.7;
        assert_eq!(peaks(&v), vec![0, 90, 165]);
    }
}
