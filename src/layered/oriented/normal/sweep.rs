//! Cached directions and a compact pair of widths for normal-strain sweeps.
//! No acceptance from partial scans. Angle order and ties follow scan().
use super::*;
use std::sync::OnceLock;

#[derive(Clone, Copy, Default)]
struct Sample {
    angle: f64,
    side: usize,
    widths: [f64; 2],
}

fn directions(n: usize) -> &'static [[f64; 3]] {
    static COARSE: OnceLock<Vec<[f64; 3]>> = OnceLock::new();
    static FINE: OnceLock<Vec<[f64; 3]>> = OnceLock::new();
    let cache = match n {
        180 => &COARSE,
        1800 => &FINE,
        _ => unreachable!(),
    };
    cache.get_or_init(|| {
        let step = 180. / n as f64;
        (-1..=n as i32)
            .map(|j| super::super::direction((j as f64 * step).rem_euclid(180.)))
            .collect()
    })
}

impl NormalSearch {
    pub(in crate::layered::oriented) fn compact(&self, n: usize) -> bool {
        pr::fast_sls()
            && matches!(n, 180 | 1800)
            && !self.crossing_bars
            && self.jump_weight.is_none()
    }
    pub(in crate::layered::oriented) fn screen(
        &self,
        n: usize,
        spacing_400: bool,
    ) -> Option<NormalEnvelope> {
        let mut r = self.fast_scan::<false, true>(n, &mut [0.; 2])?;
        if spacing_400 && r.unsupported {
            r.used_400 = true;
            r.unsupported = false;
        }
        Some(r)
    }
    // With REJECT only the existence of an over-limit width is needed.
    // The local refinement is evaluated for BOTH load durations but each
    // peak only updates its own duration, as in the reference implementation.
    pub(super) fn fast_scan<const FACES: bool, const REJECT: bool>(
        &self,
        n: usize,
        peaks: &mut [f64; 2],
    ) -> Option<NormalEnvelope> {
        debug_assert!(matches!(n, 180 | 1800) && !self.crossing_bars && self.jump_weight.is_none());
        pr::bump(pr::Search);
        pr::bump(pr::GridScan);
        let _time = pr::span(pr::SearchNs);
        let margin = if REJECT && pr::start_mode() != pr::ServiceStart::Cold {
            1e-6
        } else {
            1e-8
        };
        let initial = self.evaluate::<true>(0, 0., [1., 0., 0.]).0;
        let mut best = [Sample {
            side: 0,
            angle: 0.,
            widths: [initial.long_mm, initial.short_mm],
        }; 2];
        let mut grid = [0_f64; 2];
        let mut unsupported = false;
        let step = 180. / n as f64;
        if self.states.iter().any(Option::is_some) {
            let table = directions(n);
            for (side, peak) in peaks.iter_mut().enumerate() {
                let mut sample = |angle: f64, p: [f64; 3]| {
                    let (r, flag) = self.evaluate::<true>(side, angle, p);
                    unsupported |= flag;
                    if FACES {
                        *peak = (*peak)
                            .max(r.long_mm / self.limits[0])
                            .max(r.short_mm / self.limits[1]);
                    }
                    Sample {
                        angle,
                        side,
                        widths: [r.long_mm, r.short_mm],
                    }
                };
                for area in self.bands[side].tension {
                    let [x, y, g] = area.a.0;
                    if x + y > 0. && x + y - (x - y).hypot(g) <= 2e-12 {
                        let angle = 0.5 * g.atan2(x - y).to_degrees() + 90.;
                        let missing =
                            sample(angle, super::super::direction(angle.rem_euclid(180.)));
                        for (i, b) in best.iter_mut().enumerate() {
                            if missing.widths[i] > b.widths[i] {
                                *b = missing;
                            }
                        }
                    }
                }
                let mut prev = sample(-step, table[0]);
                let mut current = sample(0., table[1]);
                for j in 0..n {
                    let a = j as f64 * step;
                    let next = sample((j + 1) as f64 * step, table[j + 2]);
                    for i in 0..2 {
                        let w = current.widths[i];
                        if REJECT && w / self.limits[i] > 1. + margin {
                            pr::bump(pr::FastReject);
                            return None;
                        }
                        grid[i] = grid[i].max(w);
                        if w > best[i].widths[i] {
                            best[i] = current;
                        }
                        if w > 0.
                            && w >= prev.widths[i]
                            && w >= next.widths[i]
                            && (w > prev.widths[i] || w > next.widths[i])
                        {
                            let (mut l, mut r) = (a - step, a + step);
                            for _ in 0..32 {
                                let d = (r - l) / 3.;
                                let u = sample(
                                    l + d,
                                    super::super::direction((l + d).rem_euclid(180.)),
                                );
                                let v = sample(
                                    r - d,
                                    super::super::direction((r - d).rem_euclid(180.)),
                                );
                                if u.widths[i] > best[i].widths[i] {
                                    best[i] = u;
                                }
                                if v.widths[i] > best[i].widths[i] {
                                    best[i] = v;
                                }
                                if u.widths[i] < v.widths[i] {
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
        let long = self.at(best[0].side, best[0].angle).0;
        let short = if best[0].angle == best[1].angle && best[0].side == best[1].side {
            long
        } else {
            self.at(best[1].side, best[1].angle).0
        };
        Some(NormalEnvelope {
            long,
            short,
            grid_mm: grid,
            used_400: false,
            unsupported,
            utilization: (long.long_mm / self.limits[0]).max(short.short_mm / self.limits[1]),
            overstress: self.overstress,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn case(angles: &[f64]) -> NormalSearch {
        let mut bands = [Band::default(); 2];
        for (i, b) in bands.iter_mut().enumerate() {
            for &angle in angles {
                let p = crate::layered::oriented::direction(angle);
                b.all.add(p, 20.);
                b.moment.add(p, 20. * (40. + 10. * i as f64));
                for a in &mut b.tension {
                    a.a.add(p, 20.);
                    a.perimeter.add(p, 1.);
                }
            }
        }
        let branch = |applied| {
            Some(Branch {
                applied,
                before: [0.04, 0.03, 0., 0.06, 0.04, 0.04],
                after: [0.2, 0.1, 0., 0., 0., 0.],
            })
        };
        NormalSearch {
            crossing_bars: false,
            jump_weight: None,
            observations: Default::default(),
            bands,
            states: [
                branch([1.5, 0.9, -0.0001, 0.4, -0.4, -0.03]),
                branch([0.2, 1.3, 0.8, 0.1, -0.6, 0.2]),
            ],
            h: 300.,
            transition: 0.06,
            limits: [0.3, 0.4],
            overstress: false,
        }
    }

    #[test]
    fn peaks_and_full_reports_match_including_missing_directions() {
        let mut none = case(&[0., 90.]);
        none.states = [None, None];
        let mut boundary = case(&[0., 90.]);
        boundary.states[0].as_mut().unwrap().applied = [2., 0.3, -1e-5, 0., 0., 0.];
        boundary.states[1] = None;
        let mut compression = boundary.clone();
        compression.states[0].as_mut().unwrap().applied = [-1., -1., 0., 0., 0., 0.];
        let old = pr::set_fast_sls(false);
        for s in [
            none,
            compression,
            boundary,
            case(&[23.123]),
            case(&[0., 90.]),
            case(&[31., 79., 121.5]),
        ] {
            for n in [180, 1800] {
                pr::set_fast_sls(false);
                let reference = s.search(n).unwrap();
                let peaks = s.face_peaks(n).unwrap();
                pr::set_fast_sls(true);
                let actual = s.search(n).unwrap();
                assert_eq!(format!("{reference:?}"), format!("{actual:?}"));
                assert_eq!(peaks, s.face_peaks(n).unwrap());
            }
        }
        assert!(
            case(&[23.123])
                .search_with_spacing_400(180)
                .unwrap()
                .used_400
        );
        pr::set_fast_sls(old);
    }

    #[test]
    fn screening_preserves_verdict_and_special_modes_use_reference() {
        let old = pr::set_fast_sls(true);
        let mut s = case(&[23.123]);
        assert!(!s.compact(360));
        assert!(!s.crossing_bars().compact(180));
        s.jump_weight = Some(0.5);
        assert!(!s.compact(1800));
        s.jump_weight = None;
        s.limits = [0.0001; 2];
        assert!(s.screen(180, true).is_none());
        for limits in [[0.0001; 2], [0.3, 0.4], [2.; 2]] {
            s.limits = limits;
            for allow in [true, false] {
                pr::set_fast_sls(false);
                let expected = if allow {
                    s.search_with_spacing_400(180)
                } else {
                    s.search(180)
                }
                .unwrap();
                pr::set_fast_sls(true);
                assert_eq!(
                    expected.passed(),
                    s.screen(180, allow).is_some_and(|x| x.passed())
                );
            }
        }
        pr::set_fast_sls(old);
    }
}
