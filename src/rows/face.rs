use super::*;

impl Shell {
    // Search again from the fixed strength layout, independently on either
    // face. A greedy first step may have reinforced the opposite face.
    pub(crate) fn face_topup(
        &self,
        d: &[Demand],
        limits: &RowLayout,
        background: [Option<Background>; 4],
        base: &RowLayout,
        current: &RowLayout,
        initial: Direction,
    ) -> Option<(RowLayout, Verification)> {
        let study = RowStudy {
            strength_seed: Some(totals(base)),
            ..Default::default()
        };
        self.start_rows(d, limits, background, study, |mut search, q| {
            let mut budget = totals(current)
                .map(units)
                .iter()
                .sum::<u32>()
                .saturating_sub(q.iter().sum());
            let mut best = None;
            if !search.activate_peak(initial) {
                return Ok(None);
            }
            for face in 0..2 {
                for _ in 0..10 {
                    let Some((cost, proposal)) = search.on_face(q, face, budget) else {
                        break;
                    };
                    let rows = search.layout(proposal);
                    let Ok(v) = self.check_rows_with_law(d, &rows, study.law) else {
                        break;
                    };
                    let verified = if v.passed() {
                        self.check_rows(d, &rows)?
                    } else {
                        v
                    };

                    if verified.passed() {
                        budget = cost;
                        best = Some((rows, verified));
                        break;
                    }
                    if !verified
                        .cracks
                        .ok()
                        .and_then(|c| c.critical)
                        .is_some_and(|k| search.activate_peak(k))
                    {
                        break;
                    }
                }
            }
            Ok(best)
        })
        .ok()
        .flatten()
    }
}

impl Search<'_> {
    // A peak can drift after adding bars. Track the governing combination
    // around its most recent peak instead of fixing its angle.
    fn activate_peak(&mut self, k: Direction) -> bool {
        if !self.add_cut(k) {
            return false;
        }
        if let Some(&(ci, _)) = self.critical.last() {
            if !self.active_fit.contains(&ci) {
                self.active_fit.push(ci);
            }
        }
        true
    }

    // Search splits of an extra area between X and Y. The working set
    // can reject trials cheaply, but cannot certify a final layout.
    fn on_face(&mut self, base: Units, i: usize, mut budget: u32) -> Option<(u32, Units)> {
        let j = i + 2;
        let dx = self.capacity(i) - base[i];
        let dy = self.capacity(j) - base[j];
        let mut best = None;
        let mut center = 0;
        for step in [32, 16, 8, 4, 2, 1] {
            let options = if step == 32 {
                vec![0, 32, 64]
            } else if step == 16 {
                vec![16, 48]
            } else if best.is_some() {
                vec![center - step, center + step]
            } else {
                break;
            };
            for x in options {
                if !(0..=64).contains(&x) || budget <= 1 {
                    continue;
                }
                let make = |n: u32| {
                    let mut a = base;
                    let left =
                        (((n as u64 * x as u64 + 32) / 64) as u32).clamp(n.saturating_sub(dy), dx);
                    a[i] += left;
                    a[j] += n - left;
                    a
                };
                let mut hi = (budget - 1).min(dx.saturating_add(dy));
                if hi == 0 || !self.trial(make(hi), true) {
                    continue;
                }
                let mut lo = 0;
                while hi - lo > 1 {
                    let mid = lo + (hi - lo) / 2;
                    if self.trial(make(mid), true) {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                center = x;
                best = Some((hi, make(hi)));
                budget = hi;
            }
        }
        best
    }
}
