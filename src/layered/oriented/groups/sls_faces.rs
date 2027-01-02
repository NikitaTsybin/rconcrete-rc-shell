//! Selective SLS search for a large increase above the ULS layout.
use super::{Cases, Face, GroupPlan, GroupService, OrientedSection, Shell};
use crate::Demand;

impl GroupPlan {
    /// Retain the checked original if a different distribution of the
    /// supplement between faces does not pass or fails to reduce cost.
    pub fn add_service_faces(&self, d: &[Demand], lo: &[f64]) -> Result<GroupService, String> {
        self.faces_inner(d, lo, false)
    }

    pub(super) fn faces_inner(
        &self,
        d: &[Demand],
        lo: &[f64],
        confirmed: bool,
    ) -> Result<GroupService, String> {
        let mut best = self.refined_inner(d, lo, confirmed)?;
        if self.price(&best.areas) <= 2.5 * self.price(lo) || lo.is_empty() {
            return Ok(best);
        }
        let cases = Cases::new(self, d)?;
        if let Some((y, verified)) = self.face_trial(&cases, lo, &mut best) {
            best.areas = y;
            best.verified = verified;
        }
        if crate::layered::MODE.get() == crate::layered::Displacement::Scalar
            && best.areas.iter().zip(lo).all(|(a, b)| a > b)
        {
            self.polish_service(&cases, lo, &mut best);
        }
        Ok(best)
    }

    fn face_trial(
        &self,
        cases: &Cases,
        lo: &[f64],
        best: &mut GroupService,
    ) -> Option<(Vec<f64>, super::ServiceCheck)> {
        let mut sides = vec![[false; 2]; lo.len()];
        for (row, j) in self.rows.iter().zip(&self.index) {
            if let Some(j) = j {
                sides[*j][usize::from(row.face == Face::PlusZ)] = true;
            }
        }
        let cost = self.price(&best.areas);
        let count: usize = self.groups.iter().map(|g| g.layer_ids.len()).sum();
        // Coarsen only the ratios used for the second start. No rounding
        // of loads, specified rows or final areas.
        let step = cost / (5. * count as f64);
        let shape: Vec<_> = best
            .areas
            .iter()
            .map(|a| (a / step).round().max(1.))
            .collect();
        let mut scale = [cost / self.price(&shape); 2];
        let mut sweep = super::service::Envelope {
            plan: self,
            cases,
            first: 0,
            attempts: 0,
            rejected: None,
            seeds: Vec::new(),
        };
        for k in 0..11 {
            let y: Vec<_> = shape
                .iter()
                .enumerate()
                .map(|(j, a)| {
                    let [m, p] = sides[j];
                    let t = if m && p {
                        scale[0].max(scale[1])
                    } else {
                        scale[usize::from(p)]
                    };
                    (a * t).min(self.groups[j].max_cm2).max(lo[j])
                })
                .collect();
            best.attempts += 1;
            let section = OrientedSection::new(
                &Shell {
                    second_order: true,
                    ..self.shell
                },
                &self.analysis_rows(&y).ok()?,
            )
            .ok()?;
            let mut u = [0_f64; 2];
            for c in &cases.raw {
                let (f, l) = (c.norm[0], c.long[0]);
                if [f.n, f.m, l.n, l.m] == [[0.; 3]; 4] {
                    continue;
                }
                let (_, search) = section.normal_search(f, l).ok()?;
                let peaks = search.face_peaks(180).ok()?;
                for j in 0..2 {
                    u[j] = u[j].max(peaks[j]);
                }
            }
            if (k >= 4 && u.iter().all(|v| *v <= 1. && *v >= 0.9997)) || k == 10 {
                if self.price(&y) + 0.001 >= cost {
                    return None;
                }
                best.attempts += 1;
                let report = sweep.evaluate(&y, 1800, false).ok()?;
                if report.passed() {
                    cases.check(self, &y).ok()?;
                    return Some((y, report));
                }
                let idx = usize::from(
                    report.short_mm / self.shell.settings.acrcsh
                        > report.long_mm / self.shell.settings.acrcl,
                );
                u[usize::from(report.faces[idx]? == Face::PlusZ)] = report.utilization;
            }
            for j in 0..2 {
                scale[j] *= (1. + 0.72 * (u[j] - 0.99986)).clamp(0.9, 1.1);
            }
        }
        None
    }
}
