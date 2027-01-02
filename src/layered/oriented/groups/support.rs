//! Scalar ULS: support of the admissible stresses on E(t) = (a + b*t) n ⊗ n.
//! Only a strict violation may reject a trial. Never certify a design here.
use super::{GroupPlan, OrientedSection};
use crate::layered::{Displacement, Stage, MODE};

fn concrete(a: f64, b: f64) -> f64 {
    let l = a - b.abs();
    let r = a + b.abs();
    if l >= 0. {
        0.
    } else if r <= 0. {
        -a
    } else {
        l * l / (2. * (r - l))
    }
}
fn steel(w: f64, rs: f64, rsc: f64) -> f64 {
    // At negative real strain both stresses are nonpositive. Subtracting
    // concrete cannot make effective compression larger than Rsc.
    0.1 * (w * rs).max(-w * rsc)
}
const PROBES: [(f64, f64); 18] = [
    (1., 1.12),
    (1., -1.12),
    (1., 1.04),
    (1., -1.04),
    (1., 1.25),
    (1., -1.25),
    (1., 1.),
    (1., -1.),
    (1., 1.5),
    (1., -1.5),
    (1., 2.),
    (1., -2.),
    (1., 0.),
    (0., 1.),
    (0., -1.),
    (-1., 0.),
    (-1., 1.),
    (-1., -1.),
];
impl GroupPlan {
    pub(super) fn excludes_equilibrium(
        &self,
        s: &OrientedSection,
        load: crate::Forces,
        long: bool,
    ) -> bool {
        if MODE.get() != Displacement::Scalar {
            return false;
        }
        let c = &s.core;
        let m = c.material(if long {
            Stage::Sustained
        } else {
            Stage::Design
        });
        if !(m.rs >= m.rb && m.rsc > 0. && m.rb > 0. && m.eb > 0. && 0.6 * m.rb / m.eb <= m.eb0) {
            return false;
        }
        let Ok(goal) = c.target(load) else {
            return false;
        };
        let scale = goal.iter().map(|a| a.abs()).sum::<f64>() + c.h * (m.rb + m.rs.max(m.rsc)) + 1.;
        let margin = scale * 1e-9;
        if !margin.is_finite() || c.rows.len() as f64 * 32. * f64::EPSILON >= 1e-9 {
            return false;
        }
        let at_rows = c
            .rows
            .iter()
            .filter(|x| x.t.abs() > 0.25)
            .map(|row| (1., -1. / row.t));
        PROBES
            .into_iter()
            .chain(at_rows)
            .any(|(a, b)| violates(c, goal, m, a, b, margin))
    }
}

// q is work-conjugate to [N, -2000 M/h]. Normalize the virtual field,
// never the actual load. A zero or unresolved probe cannot reject a state.
fn violates(
    c: &crate::layered::Section,
    goal: [f64; 6],
    m: crate::layered::Material,
    a: f64,
    b: f64,
    high: f64,
) -> bool {
    let norm = a.abs().max(b.abs());
    if !norm.is_finite() || norm == 0. || !a.is_finite() || !b.is_finite() {
        return false;
    }
    let (a, b) = (a / norm, b / norm);
    let ext: [f64; 3] = std::array::from_fn(|i| a * goal[i] + b * goal[i + 3]);
    let conc = m.rb * c.h * concrete(a, b);
    let mut r = ext;
    for (i, row) in c.rows.iter().enumerate() {
        let p = c.vector(i);
        let u = steel(a + b * row.t, m.rs, m.rsc) * row.area;
        for j in 0..3 {
            r[j] -= u * p[j]
        }
    }
    let mid = (r[0] + r[1]) * 0.5;
    let x = (r[0] - r[1]) * 0.5;
    let radius = x.hypot(r[2]);
    if mid + radius - conc <= high {
        return false;
    }
    // Verify the actual chosen direction, with engineering shear.
    let (mut u, mut v) = if x >= 0. {
        (radius + x, r[2])
    } else {
        (r[2], radius - x)
    };
    if radius == 0. {
        u = 1.;
        v = 0.
    }
    let length = u.hypot(v);
    if !(length.is_finite() && length > 0.) {
        return false;
    }
    u /= length;
    v /= length;
    let q = [u * u, v * v, 2. * u * v];
    let dot = |y: [f64; 3]| q[0] * y[0] + q[1] * y[1] + q[2] * y[2];
    let gap = dot(r) - conc * (q[0] + q[1]);
    gap.is_finite() && gap > high
}

#[cfg(test)]
mod tests {
    use super::super::Layer;
    use super::*;
    use crate::{Settings, Shell};
    #[test]
    fn virtual_work_matches_constructed_states_and_rejects_excess_load() {
        let shell = Shell::plate(
            300.,
            Settings {
                concrete: 5,
                steel: 0,
                ..Default::default()
            },
        );
        let mut rows: Vec<Layer> =
            serde_json::from_str(include_str!("../../../../examples/grouped_wall.json")).unwrap();
        rows[1].angle_deg = 62.;
        rows[3].angle_deg = 133.;
        let p = GroupPlan::new(&shell, &rows)
            .unwrap()
            .with_second_row(1, 14., 8, 98., 22.)
            .unwrap();
        let mut state = 0x9e3779b9_u64;
        for x in [[8., 13.], [14., 20.], [14.00001, 20.], [29., 30.]] {
            let s = OrientedSection::new(&shell, &p.analysis_rows(&x).unwrap()).unwrap();
            for long in [false, true] {
                for _ in 0..250 {
                    let q = std::array::from_fn(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        (state >> 32) as f64 * 7. / 4294967296. - 3.5
                    });
                    let f = s.resultants(
                        q,
                        if long {
                            Stage::Sustained
                        } else {
                            Stage::Design
                        },
                    );
                    assert!(!p.excludes_equilibrium(&s, f, long), "{q:?} {f:?}");
                }
                for sign in [-1., 1.] {
                    let f = crate::Forces {
                        n: [3000., 4000., 90.],
                        m: [1500. * sign, -1100. * sign, 450.],
                    };
                    assert!(p.excludes_equilibrium(&s, f, long));
                }
            }
        }
    }
    #[test]
    fn triangular_support_uses_half_thickness_and_signed_moment() {
        for (a, b, area) in [
            (0., 1., 0.25),
            (0., -1., 0.25),
            (1., 2., 0.125),
            (-1., 2., 1.125),
            (-2., 1., 2.),
            (1., 1., 0.),
        ] {
            assert_eq!(concrete(a, b), area)
        }
    }

    #[test]
    fn material_envelope_units_scaling_and_fallback() {
        let rows: Vec<Layer> =
            serde_json::from_str(include_str!("../../../../examples/grouped_wall.json")).unwrap();
        for concrete in 0..crate::CONCRETE.len() {
            for steel in 0..crate::STEEL.len() {
                let shell = Shell::plate(
                    300.,
                    Settings {
                        concrete,
                        steel,
                        ..Default::default()
                    },
                );
                let p = GroupPlan::new(&shell, &rows).unwrap();
                let s = OrientedSection::new(&shell, &rows).unwrap();
                let c = &s.core;
                for long in [false, true] {
                    let stage = if long {
                        Stage::Sustained
                    } else {
                        Stage::Design
                    };
                    let m = c.material(stage);
                    // Both X rows at positive yield. 6 cm²/m × MPa = 0.6 × kN/m.
                    let limit = 0.6 * m.rs;
                    let mut f = crate::Forces {
                        n: [limit, 0., 0.],
                        m: [0.; 3],
                    };
                    assert!(!p.excludes_equilibrium(&s, f, long));
                    f.n[0] += 1e-10;
                    assert!(!p.excludes_equilibrium(&s, f, long));
                    f.n[0] += 0.01;
                    assert!(p.excludes_equilibrium(&s, f, long));
                    for sign in [-1., 1.] {
                        f.m[0] = sign * 30.;
                        let g = c.target(f).unwrap();
                        assert!((g[3] + sign * 200.).abs() < 1e-10);
                        for scale in [1e-240, 1., 1e240] {
                            assert!(violates(c, g, m, scale, -sign * scale, 1e-6));
                            assert!(!violates(c, g, m, scale, sign * scale, 1e-6));
                        }
                        for q in [
                            [0.; 6],
                            [-3.5, -1., 1., 0., 0., 0.],
                            [2., -2., 1., sign * 3., 1., -2.],
                        ] {
                            assert!(!p.excludes_equilibrium(&s, s.resultants(q, stage), long));
                        }
                    }
                    for mode in [
                        Displacement::Full,
                        Displacement::None,
                        Displacement::Transverse,
                        Displacement::Axial,
                    ] {
                        let old = MODE.replace(mode);
                        let rejected = p.excludes_equilibrium(&s, f, long);
                        MODE.set(old);
                        assert!(!rejected);
                    }
                    for x in [f64::INFINITY, f64::NAN, f64::MAX] {
                        f.n = [x; 3];
                        assert!(!p.excludes_equilibrium(&s, f, long));
                    }
                }
            }
        }
    }
}
