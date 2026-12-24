//! Linear wall stability on a one-metre strip, SP 63.13330.2018 §8.1.15.
use super::*;
type Areas = [f64; 4];

#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct WallEffect {
    pub combination: u64,
    pub long_term: bool,
    pub reverse: bool,
    pub compression_kn_m: f64,
    pub m0_kn_m_per_m: f64,
    pub d_kn_m2: f64,
    pub ncr_kn_m: f64,
    pub eta: f64,
    pub my_kn_m_per_m: f64,
}

const KS_ES: f64 = 0.7 * 200_000_000.;

fn steel(g: &Group, a: Areas) -> f64 {
    let arm = |cover: f64| (g.h * 0.5 - cover) / 1000.;
    // Es in kN/m². Convert cm²/m to m² for the strip. Only local Y bars.
    KS_ES * 1e-4 * (a[2] * arm(g.settings.asby).powi(2) + a[3] * arm(g.settings.asty).powi(2))
}

struct Bend {
    ci: usize,
    long: bool,
    reverse: bool,
    n: f64,
    m0: f64,
    db: f64,
}

// Copy one display per combination, never the mesh. Reuse that storage
// across trial areas, always amplifying immutable first-order moments.
struct Section {
    group: Group,
    combined: Vec<Combined>,
    bends: Vec<Bend>,
    factor: f64,
    ds_ref: f64,
}
impl Section {
    fn new(g: &Group, raw: &[Combined]) -> Result<Self, String> {
        g.settings.validate_source()?;
        g.settings.validate(g.h)?;
        let w = g.wall.ok_or("Не заданы параметры стены")?;
        if ![w.height_m, w.effective_m]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        {
            return Err("Некорректная высота или расчётная длина стены".into());
        }
        let i = g.displays[0];
        let mut group = g.clone();
        group.displays = vec![0];
        let mut bends = vec![];
        let mut combined = Vec::with_capacity(raw.len());
        for (ci, c) in raw.iter().enumerate() {
            let long = c.design_long[i];
            let mut reverse = [None; 2];
            for (k, f) in [c.design[i], long].into_iter().enumerate() {
                let n = -f.n[1];
                if n <= 1e-8 {
                    continue;
                }
                let both = f.m[1].abs() <= 1e-9;
                if both {
                    reverse[k] = Some(f);
                }
                for other in [false, true] {
                    if other && !both {
                        continue;
                    }
                    let sign = if other || (!both && f.m[1] < 0.) {
                        -1.
                    } else {
                        1.
                    };
                    let (m0, db) = w.first_order(g, f, long, sign, false);
                    bends.push(Bend {
                        ci,
                        long: k == 1,
                        reverse: other,
                        n,
                        m0,
                        db,
                    });
                }
            }
            combined.push(Combined {
                id: c.id,
                design: vec![c.design[i]],
                design_long: vec![long],
                norm: vec![c.norm[i]],
                long: vec![c.long[i]],
                reverse: if reverse.iter().any(Option::is_some) {
                    BTreeMap::from([(0, reverse)])
                } else {
                    BTreeMap::new()
                },
                wall_errors: BTreeMap::new(),
            });
        }
        Ok(Self {
            group,
            combined,
            bends,
            ds_ref: KS_ES * (g.h / 1000.).powi(3) / 12.,
            factor: std::f64::consts::PI.powi(2) / w.effective_m.powi(2),
        })
    }
    fn update(&mut self, ds: f64, mut report: impl FnMut(WallEffect)) -> Result<(), String> {
        if !ds.is_finite() || ds < 0. || ds >= self.ds_ref {
            return Err("Проверьте момент инерции вертикальной арматуры и размеры стены".into());
        }
        for b in &self.bends {
            let c = &mut self.combined[b.ci];
            // I_sy / I_gross = ds / ds_ref. Remove the concrete contribution
            // at the same Y rows as the steel term, per load combination.
            let d = b.db * (1. - ds / self.ds_ref) + ds;
            let cr = self.factor * d;
            if !cr.is_finite() || cr <= b.n {
                return Err(format!(
                    "Сочетание {} · Продольный изгиб: N = {:.2} кН/м, Ncr = {:.2} кН/м",
                    c.id, b.n, cr
                ));
            }
            let eta = 1. / (1. - b.n / cr);
            let my = b.m0 * eta;
            if !my.is_finite() {
                return Err("Некорректный момент стены".into());
            }
            let f = if b.reverse {
                c.reverse.get_mut(&0).unwrap()[usize::from(b.long)]
                    .as_mut()
                    .unwrap()
            } else if b.long {
                &mut c.design_long[0]
            } else {
                &mut c.design[0]
            };
            f.m[1] = my;
            report(WallEffect {
                combination: c.id,
                long_term: b.long,
                reverse: b.reverse,
                compression_kn_m: b.n,
                m0_kn_m_per_m: b.m0,
                d_kn_m2: d,
                ncr_kn_m: cr,
                eta,
                my_kn_m_per_m: my,
            });
        }
        Ok(())
    }
    fn check(&mut self, a: Areas, cancel: &AtomicBool, cell: &mut Cell) -> Result<bool, String> {
        if cancel.load(Ordering::Relaxed) {
            return Err("Отменено".into());
        }
        if self.update(steel(&self.group, a), |_| {}).is_err() {
            return Ok(false);
        }
        if let Some(f) = section::fixed_strength(&self.group, &self.combined, a, cancel)? {
            cell.governing_strength = f.combination;
            cell.governing_angle = Some(f.angle_rad);
            return Ok(false);
        }
        Ok(true)
    }
    fn size(
        &mut self,
        models: &Models,
        cancel: &AtomicBool,
        cell: &mut Cell,
    ) -> Result<(), String> {
        let g = &self.group;
        let min = ((g.settings.minimum_percent * g.h / 10.).max(0.5) * 100.).ceil() / 100.;
        let max = g.settings.maximum_area(g.h);
        if min > max {
            return Err("Минимальная площадь превышает допустимую".into());
        }
        if self.check([min; 4], cancel, cell)? {
            // Keep directional labels even when the minimum already suffices.
            let mut peak = -1.;
            for angle in adaptive_angles(&self.group, &self.combined) {
                for c in &self.combined {
                    for (f, _) in c.strength(0) {
                        let [n, m] = f.angle(angle);
                        let demand = n.abs() + m.abs() * 6000. / self.group.h;
                        if demand >= peak {
                            peak = demand;
                            cell.governing_strength = c.id;
                            cell.governing_angle = Some(angle);
                        }
                    }
                }
            }
            cell.areas = [min; 4];
            return Ok(());
        }
        // A bounded seed even if concrete alone is unstable. Eta <= 2
        // is only a target for this proposal. Never clamp a checked moment.
        let target = self
            .bends
            .iter()
            .map(|b| (2. * b.n / self.factor - b.db) / (1. - b.db / self.ds_ref))
            .fold(steel(&self.group, [min; 4]), f64::max);
        let cap = steel(&self.group, [max; 4]);
        self.update(target.min(cap), |_| {})?;
        let p = design_cell_core(models, &self.group, &self.combined, cancel, 0, cell.clone());
        let mut base = if p.diagnostic.is_empty() {
            p.areas
        } else {
            [max; 4]
        };
        let mut growth = 0;
        while !self.check(base, cancel, cell)? {
            if base == [max; 4] {
                self.update(cap, |_| {})?;
                return Err(format!("НДМ: прочность стены не подтверждена в сочетании {} при пределе {max} см²/м на слой",cell.governing_strength));
            }
            growth += 1;
            base = if growth >= 18 {
                [max; 4]
            } else {
                base.map(|x| ((x * 1.15 * 100.).ceil() / 100.).min(max))
            };
        }
        cell.areas = base;
        let (mut lo, mut hi) = (0., 1.);
        for _ in 0..16 {
            if base.iter().all(|x| (x - min) * (hi - lo) <= 0.01) {
                break;
            }
            let mid = (lo + hi) * 0.5;
            let a = base.map(|x| (((min + (x - min) * mid) * 100.).ceil() / 100.).min(max));
            if self.check(a, cancel, cell)? {
                hi = mid;
                cell.areas = a;
            } else {
                lo = mid;
            }
        }
        Ok(())
    }
}

pub(super) fn fixed(
    g: &Group,
    raw: &[Combined],
    a: Areas,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    fixed_ds(g, raw, steel(g, a))
}

pub(super) fn fixed_rows(
    g: &Group,
    raw: &[Combined],
    iy_m4: f64,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    fixed_ds(g, raw, KS_ES * iy_m4)
}

fn fixed_ds(
    g: &Group,
    raw: &[Combined],
    ds: f64,
) -> Result<(Vec<Combined>, Vec<WallEffect>), String> {
    let mut s = Section::new(g, raw)?;
    let mut effects = vec![];
    s.update(ds, |e| effects.push(e))?;
    Ok((s.combined, effects))
}

pub(super) fn design(
    models: &Models,
    g: &Group,
    raw: &[Combined],
    cancel: &AtomicBool,
    stage: usize,
    mut cell: Cell,
) -> Cell {
    let result = (|| -> Result<(), String> {
        let mut s = Section::new(g, raw)?;
        if stage == 0 {
            s.size(models, cancel, &mut cell)?;
            cell.verified = true;
            return Ok(());
        }
        let before = cell.areas;
        s.update(steel(g, before), |_| {})?;
        cell = design_cell(models, &s.group, &s.combined, cancel, stage, cell.clone());
        if !cell.diagnostic.is_empty() || before == cell.areas {
            return Ok(());
        }
        // The standard crack loop checks ULS at its starting moments.
        // Rebuild the directions and both checks for the actual final layout.
        let final_areas = cell.areas;
        if !s.check(final_areas, cancel, &mut cell)? {
            return Err("После добора арматуры не подтверждена прочность стены".into());
        }
        let (report, worst) = service_pass(models, &s.group, &s.combined, cell.areas, cancel)?;
        if worst.is_some() {
            return Err("После уточнения жёсткости не подтверждено раскрытие трещин".into());
        }
        cell.crack_short = report.crack_short;
        cell.crack_long = report.crack_long;
        cell.crack_ratio = report.crack_ratio;
        cell.governing_crack = report.governing_crack;
        Ok(())
    })();
    if let Err(e) = result {
        cell.verified = false;
        cell.service_verified = false;
        cell.diagnostic = e;
    }
    cell
}
