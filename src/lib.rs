//! Reinforcement of concrete plates and walls. See [`Shell`] for the single-section API.
//! The batch API [`run`] and [`DesignJob`] use the same mechanical model.
mod design;
/// Экспериментальный подбор и проверка по совместному равновесию шести усилий.
pub mod layered;
pub mod ndm;
mod table;
pub use rows::{DesignMethod, WoodLimit, WoodRule};
mod rows;
pub use rows::review::Review;
mod section;
mod wall;
pub use rows::{Background, BarRow, LayeredFailure, RowDesign, RowLayout};
pub use section::*;
use std::collections::BTreeMap;
use std::sync::{
    atomic::{AtomicBool, AtomicUsize, Ordering},
    Arc,
};
pub use wall::WallEffect;
#[derive(Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Method {
    #[default]
    #[serde(alias = "Ml")] // Read old project settings using direct NDM.
    Ndm,
}
#[derive(Default)]
pub struct Progress {
    pub stage: AtomicUsize,
    pub done: [AtomicUsize; 3],
    pub elapsed_ms: [AtomicUsize; 3],
    pub unchanged: AtomicUsize,
    pub crack_phase: Arc<AtomicUsize>,
    pub corrected: AtomicUsize,
    pub stage_stats: [std::sync::Mutex<ndm::Stats>; 3],
}
pub const STAGES: [&str; 3] = [
    "НДМ: подбор площадей",
    "НДМ: проверка прочности",
    "НДМ: образование и раскрытие трещин",
];
pub const CONCRETE: [(&str, f64, f64, f64, f64); 10] = [
    ("B15", 8.5, 24000., 11., 1.1),
    ("B20", 11.5, 27500., 15., 1.35),
    ("B25", 14.5, 30000., 18.5, 1.55),
    ("B30", 17., 32500., 22., 1.75),
    ("B35", 19.5, 34500., 25.5, 1.95),
    ("B40", 22., 36000., 29., 2.1),
    ("B45", 25., 37000., 32., 2.25),
    ("B50", 27.5, 38000., 36., 2.45),
    ("B55", 30., 39000., 39.5, 2.6),
    ("B60", 33., 39500., 43., 2.75),
];
pub const STEEL: [(&str, f64, f64, f64); 2] =
    [("A500", 435., 400., 500.), ("A400", 340., 340., 390.)];
/// Способ учёта случайного эксцентриситета при сжатии вдоль Y.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum WallEccentricity {
    /// Статически неопределимая система. Ограничиваем эксцентриситет снизу.
    #[default]
    Minimum,
    /// Проверяем оба знака добавочного эксцентриситета при сжатии.
    Add,
    /// Случайный эксцентриситет уже включён в переданные моменты.
    Included,
}
impl WallEccentricity {
    fn signed_moment(self, moment: f64, n: f64, accidental: f64, direction: f64) -> f64 {
        match self {
            Self::Minimum => direction * moment.abs().max(n * accidental),
            Self::Add => moment + direction * n * accidental,
            Self::Included => moment,
        }
    }
}

/// Путь нагружения для напряжений в момент образования трещины.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum CrackPath {
    #[default]
    Proportional,
    /// Сначала мембранная нагрузка, затем моменты при постоянной мембранной нагрузке.
    FixedN,
}
/// Коэффициенты условий работы для первой группы. Сервисные диаграммы не меняются.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ConcreteFactors {
    pub gamma_b1_short: f64,
    pub gamma_b1_long: f64,
    /// 0,85 при вертикальном бетонировании слоем выше 1,5 м.
    pub gamma_b3: f64,
    pub additional_rb: f64,
    pub additional_rbt: f64,
}
impl Default for ConcreteFactors {
    fn default() -> Self {
        Self {
            gamma_b1_short: 1.,
            gamma_b1_long: 0.9,
            gamma_b3: 1.,
            additional_rb: 1.,
            additional_rbt: 1.,
        }
    }
}
impl ConcreteFactors {
    /// Множители для Rb и Rbt. В ПС1 растянутый бетон отключён.
    pub fn multipliers(self, sustained: bool) -> [f64; 2] {
        let duration = if sustained {
            self.gamma_b1_long
        } else {
            self.gamma_b1_short
        };
        [
            duration * self.gamma_b3 * self.additional_rb,
            duration * self.additional_rbt,
        ]
    }
    fn validate(self, concrete: usize) -> Result<(), String> {
        if [
            self.gamma_b1_short,
            self.gamma_b1_long,
            self.gamma_b3,
            self.additional_rb,
            self.additional_rbt,
        ]
        .into_iter()
        .chain(self.multipliers(true))
        .chain(self.multipliers(false))
        .any(|x| !x.is_finite() || x <= 0. || !(100. * x).is_finite())
        {
            return Err("Проверьте коэффициенты условий работы бетона".into());
        }
        let Some(&(_, rb, eb, ..)) = CONCRETE.get(concrete) else {
            return Err("Проверьте класс бетона".into());
        };
        for sustained in [false, true] {
            let strength = rb * self.multipliers(sustained)[0];
            let knee = 0.6 * strength / eb;
            if !(knee > 0. && knee < 0.002 && (0.4 * strength / (0.002 - knee)).is_finite()) {
                return Err(
                    "Коэффициенты Rb нарушают порядок точек диаграммы сжатия бетона".into(),
                );
            }
        }
        Ok(())
    }
}
/// Диаметр ограничен диапазоном входных стержней. На границе Ø40
/// округление отношения площади к периметру может дать 40 + 1 ulp.
fn equivalent_diameter(area: f64, perimeter: f64) -> f64 {
    (area / perimeter).clamp(6., 40.)
}
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Settings {
    pub concrete: usize,
    pub concrete_factors: ConcreteFactors,
    pub crack_path: CrackPath,
    pub steel: usize,
    pub asbx: f64,
    pub asby: f64,
    pub astx: f64,
    pub asty: f64,
    pub diameter_mm: f64,
    pub minimum_percent: f64,
    /// Upper bound per face and direction, in percent. Missing or null means 5%.
    pub maximum_percent: Option<f64>,
    pub acrcl: f64,
    pub acrcsh: f64,
    pub wall_height: bool,
    pub wall_eccentricity: WallEccentricity,
    pub wall_height_mm: Option<f64>,
    pub wall_length_factor: f64,
    pub wall_length_from_analysis: bool,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            concrete: 2,
            concrete_factors: ConcreteFactors::default(),
            crack_path: CrackPath::default(),
            steel: 0,
            asbx: 35.,
            asby: 45.,
            astx: 45.,
            asty: 35.,
            diameter_mm: 12.,
            minimum_percent: 0.1,
            maximum_percent: Some(Self::DEFAULT_MAXIMUM_PERCENT),
            acrcl: 0.3,
            acrcsh: 0.4,
            wall_height: false,
            wall_eccentricity: WallEccentricity::Minimum,
            wall_height_mm: None,
            wall_length_factor: 1.,
            wall_length_from_analysis: false,
        }
    }
}
impl Settings {
    pub fn validate_source(self) -> Result<(), String> {
        self.concrete_factors.validate(self.concrete)?;
        if self.concrete >= CONCRETE.len()
            || self.steel >= STEEL.len()
            || [self.asbx, self.asby, self.astx, self.asty]
                .iter()
                .any(|v| !v.is_finite() || *v <= 0.)
            || !self.diameter_mm.is_finite()
            || !(6. ..=40.).contains(&self.diameter_mm)
            || !self.acrcl.is_finite()
            || self.acrcl <= 0.
            || !self.acrcsh.is_finite()
            || self.acrcsh <= 0.
            || !self.minimum_percent.is_finite()
            || !(0.01..=10.).contains(&self.minimum_percent)
        {
            return Err("Некорректные параметры армирования".into());
        }
        self.validate_maximum()?;
        if self.wall_height
            && (!self.wall_length_factor.is_finite()
                || self.wall_length_factor <= 0.
                || self
                    .wall_height_mm
                    .is_some_and(|h| !h.is_finite() || h <= 0.))
        {
            return Err("Проверьте высоту стены и коэффициент расчётной длины".into());
        }
        Ok(())
    }
    pub fn validate(self, h: f64) -> Result<(), String> {
        self.concrete_factors.validate(self.concrete)?;
        if self.concrete >= CONCRETE.len()
            || self.steel >= STEEL.len()
            || !h.is_finite()
            || h <= 0.
            || [self.asbx, self.asby, self.astx, self.asty]
                .iter()
                .any(|v| !v.is_finite() || *v <= 0. || *v >= h * 0.5)
            || !self.diameter_mm.is_finite()
            || !(6. ..=40.).contains(&self.diameter_mm)
            || !self.acrcl.is_finite()
            || self.acrcl <= 0.
            || !self.acrcsh.is_finite()
            || self.acrcsh <= 0.
            || !self.minimum_percent.is_finite()
            || !(0.01..=10.).contains(&self.minimum_percent)
        {
            return Err(
                "Проверьте классы, привязки (0<a<h/2), диаметр 6–40 мм и минимальный процент"
                    .into(),
            );
        }
        self.validate_maximum()
    }
    fn validate_maximum(self) -> Result<(), String> {
        let v = self
            .maximum_percent
            .unwrap_or(Self::DEFAULT_MAXIMUM_PERCENT);
        if !v.is_finite() || v < self.minimum_percent || v > 100. {
            return Err(
                "Максимальный процент армирования должен быть не ниже минимального и не выше 100 %"
                    .into(),
            );
        }
        Ok(())
    }
    const DEFAULT_MAXIMUM_PERCENT: f64 = 5.;
    fn area_limit(self, h: f64) -> f64 {
        self.maximum_percent
            .unwrap_or(Self::DEFAULT_MAXIMUM_PERCENT)
            * h
            / 10.
    }
    // Discrete sizing must never round a non-integral cap upwards.
    fn maximum_area(self, h: f64) -> f64 {
        ((self.area_limit(h) * 100. + 1e-9).floor()) / 100.
    }
    fn section(self, h: f64, ab: f64, at: f64, service: bool) -> ndm::Section {
        let (_, rb, eb, rbser, rt) = CONCRETE[self.concrete];
        let (_, rs, rsc, rsser) = STEEL[self.steel];
        ndm::Section {
            h,
            ab,
            at,
            rb: if service { rbser } else { rb },
            eb,
            rt,
            rs: if service { rsser } else { rs },
            rsc: if service { rsser } else { rsc },
        }
    }
}
#[derive(Clone, Copy, Debug, Default, serde::Serialize, serde::Deserialize)]
/// Membrane forces in kN/m (tension positive), moments in kN·m/m
/// (positive stretches bottom). Both tensors are ordered X, Y, XY.
pub struct Forces {
    pub n: [f64; 3],
    pub m: [f64; 3],
}
impl Forces {
    // Both principal directions of each non-isotropic tensor. Even a very
    // short cracked interval can be invisible on an integer angle grid.
    fn principal_angles(self) -> impl Iterator<Item = f64> {
        [self.n, self.m]
            .into_iter()
            .filter(|[x, y, xy]| x != y || *xy != 0.)
            .flat_map(|[x, y, xy]| {
                let a = 0.5 * (2. * xy).atan2(x - y);
                [
                    a.rem_euclid(std::f64::consts::PI),
                    a + std::f64::consts::FRAC_PI_2,
                ]
            })
    }
    pub fn angle(self, angle: f64) -> [f64; 2] {
        let (c, s) = (angle.cos(), angle.sin());
        [
            self.n[0] * c * c + self.n[1] * s * s + 2. * self.n[2] * c * s,
            self.m[0] * c * c + self.m[1] * s * s + 2. * self.m[2] * c * s,
        ]
    }
}
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Group {
    pub id: u64,
    /// Rendering aliases of one physical section. All must carry identical actions.
    pub displays: Vec<usize>,
    pub h: f64,
    pub settings: Settings,
    #[serde(default)]
    pub wall: Option<Wall>,
}
#[derive(Clone, Copy, serde::Serialize, serde::Deserialize)]
pub struct Wall {
    /// Ключ одной физической группы КЭ для wall_value_for. Для нескольких
    /// представлений одной группы используйте Group::displays.
    pub surface: usize,
    pub height_m: f64,
    pub effective_m: f64,
}
impl Wall {
    fn accidental(self, h_mm: f64) -> f64 {
        (self.height_m / 600.).max(h_mm / 30000.).max(0.010)
    }
    fn both_signs(self, g: &Group, f: Forces) -> bool {
        g.settings.wall_eccentricity == WallEccentricity::Add
            || f.m[1].abs() <= 1e-9
            || (g.settings.wall_eccentricity == WallEccentricity::Minimum
                && f.m[1].abs() < -f.n[1] * self.accidental(g.h))
    }

    fn moments(
        self,
        group: &Group,
        full: Forces,
        long: Forces,
        tangent: bool,
    ) -> Result<(Forces, Option<Forces>), String> {
        let n = -full.n[1];
        if n <= 1e-8 {
            return Ok((full, None));
        }
        if !self.height_m.is_finite()
            || self.height_m <= 0.
            || !self.effective_m.is_finite()
            || self.effective_m <= 0.
        {
            return Err("Некорректная высота или расчётная длина стены".into());
        }
        let moment = full.m[1];
        let amplified = |direction: f64| {
            let (m0, d) = self.first_order(group, full, long, direction, tangent);
            if tangent {
                return Ok(m0);
            }
            let critical = std::f64::consts::PI.powi(2) * d / self.effective_m.powi(2);
            if n >= critical {
                return Err(format!(
                    "Продольный изгиб: сжатие {:.1} кН/м достигло Ncr {:.1} кН/м",
                    n, critical
                ));
            }
            Ok(m0 / (1. - n / critical))
        };
        let mut adjusted = full;
        let both = self.both_signs(group, full);
        adjusted.m[1] = amplified(if !both && moment < 0. { -1. } else { 1. })?;
        let reverse = if both {
            let mut other = adjusted;
            other.m[1] = amplified(-1.)?;
            Some(other)
        } else {
            None
        };
        Ok((adjusted, reverse))
    }
    // Signed first-order moment (including accidental eccentricity) and
    // concrete rigidity for a metre of wall. Caller checks compression.
    fn first_order(
        self,
        group: &Group,
        full: Forces,
        long: Forces,
        direction: f64,
        tangent: bool,
    ) -> (f64, f64) {
        let n = -full.n[1];
        let thickness = group.h / 1000.;
        let accidental = self.accidental(group.h);
        let moment = full.m[1];
        let policy = group.settings.wall_eccentricity;
        // В Add знак добавки согласован для полной и длительной частей.
        // Грань и плечо определяет знак уже полученного момента.
        let m0 = policy.signed_moment(moment, n, accidental, direction);
        if tangent {
            return (m0, 0.);
        }
        let magnitude = m0.abs();
        let eccentricity = magnitude / n;
        let bending = if m0 == 0. { direction } else { m0.signum() };
        let cover = if bending > 0. {
            group.settings.asby
        } else {
            group.settings.asty
        };
        let arm = (group.h * 0.5 - cover) / 1000.;
        let long_y = if long.n[1] < 0. {
            let sign = if self.both_signs(group, long) {
                direction
            } else {
                long.m[1].signum()
            };
            policy.signed_moment(long.m[1], -long.n[1], accidental, sign)
        } else {
            long.m[1]
        };
        let long_moment = bending * long_y - long.n[1] * arm;
        let phi = 1. + (long_moment / (magnitude + n * arm)).clamp(0., 1.);
        let delta = (eccentricity / thickness).clamp(0.15, 1.5);
        let eb = CONCRETE[group.settings.concrete].2 * 1000.;
        let d = 0.15 / (phi * (0.3 + delta)) * eb * thickness.powi(3) / 12.;
        (m0, d)
    }
}
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Combination {
    pub id: u64,
    /// (case id, multiplier) pairs, already including load and duration factors.
    pub design: Vec<(u64, f64)>,
    pub design_long: Vec<(u64, f64)>,
    pub normative: Vec<(u64, f64)>,
    pub normative_long: Vec<(u64, f64)>,
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Input {
    #[serde(default)]
    pub method: Method,
    pub groups: Vec<Group>,
    pub cases: BTreeMap<u64, Vec<Forces>>,
    /// В пределах пакета каждое сочетание должно иметь уникальный номер.
    pub combinations: Vec<Combination>,
    /// В пакетном расчёте группы покрывают каждый индекс 0..display_count ровно один раз.
    pub display_count: usize,
    #[serde(default)]
    pub nonlinear_offset: Option<Vec<Forces>>,
    /// Прогибы уже учтены в усилиях. None сохраняет поведение старых файлов.
    #[serde(default)]
    pub second_order: Option<bool>,
}
impl Input {
    pub fn includes_second_order(&self) -> bool {
        self.second_order.unwrap_or(self.nonlinear_offset.is_some())
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum AreaView {
    #[default]
    Total,
    Strength,
    CrackIncrement,
}
impl AreaView {
    pub fn label(self) -> &'static str {
        match self {
            Self::Total => "Полная",
            Self::Strength => "Прочность",
            Self::CrackIncrement => "Трещин",
        }
    }
}
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Cell {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<Review>,
    /// As1 lower X, As2 upper X, As3 lower Y, As4 upper Y, cm²/m.
    pub areas: [f64; 4],
    /// Verified ULS reinforcement before any serviceability increase.
    #[serde(default)]
    pub strength_areas: Option<[f64; 4]>,
    pub crack_short: f64,
    pub crack_long: f64,
    pub crack_ratio: f64,
    pub verified: bool,
    pub service_verified: bool,
    pub diagnostic: String,
    pub governing_strength: u64,
    #[serde(default)]
    pub governing_angle: Option<f64>,
    pub governing_crack: u64,
}
#[derive(serde::Serialize, serde::Deserialize)]
pub struct Output {
    pub cells: Vec<Cell>,
    pub physical_count: usize,
    pub errors: Vec<(u64, String)>,
    #[serde(default)]
    pub wall_displays: BTreeMap<usize, usize>,
}
/// Result channels. Numeric display IDs are only needed by the FEM adapter.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OutputField {
    BottomX,
    TopX,
    BottomY,
    TopY,
    ShortWidth,
    LongWidth,
    CrackRatio,
}
impl TryFrom<usize> for OutputField {
    type Error = ();
    fn try_from(field: usize) -> Result<Self, ()> {
        match field {
            26 => Ok(Self::BottomX),
            27 => Ok(Self::TopX),
            28 => Ok(Self::BottomY),
            29 => Ok(Self::TopY),
            30 => Ok(Self::ShortWidth),
            31 => Ok(Self::LongWidth),
            32 => Ok(Self::CrackRatio),
            _ => Err(()),
        }
    }
}
impl Output {
    pub fn wall_value_for(&self, field: usize, surface: usize, view: AreaView) -> Option<f64> {
        Some(self.value_for(field, *self.wall_displays.get(&surface)?, view))
    }

    pub fn value_for(&self, field: usize, index: usize, view: AreaView) -> f64 {
        OutputField::try_from(field).map_or(f64::NAN, |f| self.field(f, index, view))
    }
    pub fn value(&self, field: usize, index: usize) -> f64 {
        self.value_for(field, index, AreaView::Total)
    }
    pub fn field(&self, field: OutputField, index: usize, view: AreaView) -> f64 {
        let Some(cell) = self.cells.get(index) else {
            return f64::NAN;
        };
        use OutputField::*;
        let i = match field {
            BottomX => 0,
            TopX => 1,
            BottomY => 2,
            TopY => 3,
            ShortWidth if cell.service_verified => return cell.crack_short,
            LongWidth if cell.service_verified => return cell.crack_long,
            CrackRatio if cell.service_verified => return cell.crack_ratio,
            _ => return f64::NAN,
        };
        if !cell.verified {
            return f64::NAN;
        }
        match (view, cell.strength_areas) {
            (AreaView::Total, _) if cell.service_verified => cell.areas[i],
            (AreaView::Strength, Some(strength)) => strength[i],
            (AreaView::CrackIncrement, Some(strength)) if cell.service_verified => {
                (cell.areas[i] - strength[i]).max(0.)
            }
            _ => f64::NAN,
        }
    }
}
fn directional(areas: [f64; 4], settings: Settings, angle: f64) -> ([f64; 2], [f64; 2]) {
    let c = angle.cos().powi(2);
    let s = angle.sin().powi(2);
    let pair = [areas[0] * c + areas[2] * s, areas[1] * c + areas[3] * s];
    let cover = [
        (areas[0] * c * settings.asbx + areas[2] * s * settings.asby) / pair[0],
        (areas[1] * c * settings.astx + areas[3] * s * settings.asty) / pair[1],
    ];
    (pair, cover)
}
#[derive(Clone)]
struct Combined {
    id: u64,
    design: Vec<Forces>,
    design_long: Vec<Forces>,
    norm: Vec<Forces>,
    long: Vec<Forces>,
    reverse: BTreeMap<usize, [Option<Forces>; 2]>,
    wall_errors: BTreeMap<usize, String>,
}
// Длительность задаёт сам набор усилий, включая обратный эксцентриситет стены.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Duration {
    Short,
    Sustained,
}
impl Duration {
    fn apply(self, section: &mut ndm::Section, factors: ConcreteFactors) {
        section.rb *= factors.multipliers(self == Self::Sustained)[0];
        if self == Self::Sustained {
            // СП 63.13330.2018, табл. 6.14 для поддерживаемых А400 и А500.
            section.rsc = section.rs.min(500.);
        }
    }
}
#[test]
fn steel_compression_depends_on_design_duration() {
    for (steel, rs, short, long, service) in
        [(0, 435., 400., 435., 500.), (1, 340., 340., 340., 390.)]
    {
        let settings = Settings {
            steel,
            ..Settings::default()
        };
        let original = settings.section(300., 40., 40., false);
        for (duration, rsc, ratio) in [
            (Duration::Short, short, 1.),
            (Duration::Sustained, long, 0.9),
        ] {
            let mut q = original;
            duration.apply(&mut q, settings.concrete_factors);
            assert_eq!(q.rb, original.rb * ratio);
            assert_eq!(q.rs, rs);
            assert_eq!(q.steel(-0.0025), -rsc);
            assert_eq!(q.steel(-0.001), -200.);
        }
        let service_section = settings.section(300., 40., 40., true);
        assert_eq!(service_section.rsc, service);
    }
}
impl Combined {
    fn strength(&self, i: usize) -> impl Iterator<Item = (Forces, Duration)> + '_ {
        let reverse = self.reverse.get(&i).copied().unwrap_or_default();
        [
            (Some(self.design[i]), Duration::Short),
            (reverse[0], Duration::Short),
            (Some(self.design_long[i]), Duration::Sustained),
            (reverse[1], Duration::Sustained),
        ]
        .into_iter()
        .filter_map(|(value, duration)| value.map(|forces| (forces, duration)))
    }
}
impl Group {
    fn validate_aliases(&self, input: &Input) -> Result<(), String> {
        if self.displays.len() < 2 {
            return Ok(());
        }
        for values in input.cases.values().chain(input.nonlinear_offset.iter()) {
            let base = values
                .get(self.displays[0])
                .ok_or("Индекс сечения вне диапазона")?;
            if self.displays[1..]
                .iter()
                .any(|&i| values.get(i).is_none_or(|v| v.n != base.n || v.m != base.m))
            {
                return Err(format!(
                    "Для одного сечения {} заданы разные усилия. Разделите группу.",
                    self.id
                ));
            }
        }
        Ok(())
    }
}
fn combinations(input: &Input) -> Result<Vec<Combined>, String> {
    if input.combinations.is_empty() {
        return Err("Добавьте хотя бы одно сочетание".into());
    }
    if input.groups.is_empty() || input.display_count == 0 {
        return Err("Нет расчётных сечений".into());
    }
    let mut assigned = vec![false; input.display_count];
    let mut surfaces = BTreeMap::new();
    for group in &input.groups {
        if input.groups.len() > 1 {
            if let Some(wall) = group.wall {
                if let Some(first) = surfaces.insert(wall.surface, group.id) {
                    return Err(format!(
                        "Повторный индекс поверхности стены {} у групп {} и {}",
                        wall.surface, first, group.id
                    ));
                }
            }
        }
        group.validate_aliases(input)?;
        if group.displays.is_empty() {
            return Err(format!("Не задан индекс сечения {}", group.id));
        }
        for &i in &group.displays {
            let slot = assigned.get_mut(i).ok_or("Индекс сечения вне диапазона")?;
            if std::mem::replace(slot, true) {
                return Err(format!("Повторный индекс сечения {i}"));
            }
        }
    }
    if let Some(i) = assigned.iter().position(|&used| !used) {
        return Err(format!("Индекс сечения {i} не назначен ни одной группе"));
    }
    let mut out = vec![];
    for combination in &input.combinations {
        let build = |weights: &[(u64, f64)]| -> Result<Vec<Forces>, String> {
            let mut output = vec![Forces::default(); input.display_count];
            let total = weights.iter().map(|(_, weight)| weight).sum::<f64>();
            let mut components = Vec::with_capacity(weights.len() + 1);
            for (case, weight) in weights.iter().copied().filter(|(_, w)| *w != 0.) {
                components.push((
                    input
                        .cases
                        .get(&case)
                        .ok_or("Не все загружения рассчитаны")?,
                    weight,
                ));
            }
            if let Some(offset) = &input.nonlinear_offset {
                components.push((offset, 1. - total));
            }
            for (values, weight) in components {
                if values.len() != output.len() {
                    return Err("Результаты относятся к разным сеткам".into());
                }
                for (target, source) in output.iter_mut().zip(values) {
                    for i in 0..3 {
                        target.n[i] += weight * source.n[i];
                        target.m[i] += weight * source.m[i];
                    }
                }
            }
            if output
                .iter()
                .any(|f| f.n.iter().chain(&f.m).any(|x| !x.is_finite()))
            {
                return Err(format!(
                    "Некорректные усилия в сочетании {}",
                    combination.id
                ));
            }
            Ok(output)
        };
        let mut combined = Combined {
            id: combination.id,
            design: build(&combination.design)?,
            design_long: build(&combination.design_long)?,
            norm: build(&combination.normative)?,
            long: build(&combination.normative_long)?,
            reverse: Default::default(),
            wall_errors: Default::default(),
        };
        for group in input
            .groups
            .iter()
            // Linear wall amplification depends on the trial reinforcement.
            // Second-order input still needs the accidental eccentricity floor.
            .filter(|group| input.includes_second_order() && group.settings.wall_height)
        {
            let Some(wall) = group.wall else {
                continue;
            };
            let i = group.displays[0];
            let correct = || {
                group.settings.validate_source()?;
                group.settings.validate(group.h)?;
                let full = combined.design[i];
                let long = combined.design_long[i];
                let tangent = input.includes_second_order();
                Ok::<_, String>((
                    wall.moments(group, full, long, tangent)?,
                    wall.moments(group, long, long, tangent)?,
                ))
            };
            match correct() {
                Ok(((full, full_reverse), (long, long_reverse))) => {
                    combined.design[i] = full;
                    combined.design_long[i] = long;
                    if full_reverse.is_some() || long_reverse.is_some() {
                        combined.reverse.insert(i, [full_reverse, long_reverse]);
                    }
                }
                Err(error) => {
                    combined.wall_errors.insert(i, error);
                }
            }
        }
        out.push(combined);
    }
    Ok(out)
}
const INITIAL_ANGLE_STEP_DEG: usize = 15;
const MIN_ANGLE_STEP_DEG: usize = 1;

// Adapt angular sampling to the curvature of the transformed force tensors.
// Integer degrees make the terminal step exactly 1 degree, rather than the
// 0.9375 degrees obtained by repeatedly bisecting a 15-degree interval.
fn adaptive_angles(group: &Group, combined: &[Combined]) -> Vec<f64> {
    let i = group.displays[0];
    let mut tensors: Vec<[f64; 3]> = combined
        .iter()
        .flat_map(|c| {
            [&c.design, &c.design_long, &c.norm, &c.long]
                .into_iter()
                .flat_map(move |v| [v[i].n, v[i].m])
        })
        .collect();
    for reversed in combined
        .iter()
        .filter_map(|c| c.reverse.get(&i))
        .flatten()
        .flatten()
    {
        tensors.push(reversed.m);
    }
    fn split(a: usize, b: usize, tensors: &[[f64; 3]], out: &mut Vec<f64>) {
        if b - a <= MIN_ANGLE_STEP_DEG {
            out.push((a as f64).to_radians());
            return;
        }
        let m = a + (b - a) / 2;
        let fraction = (m - a) as f64 / (b - a) as f64;
        // Tensor projections contain sin(2 theta) and cos(2 theta). Tie their
        // interpolation tolerance to the requested terminal angular resolution;
        // the old 1% tolerance stopped refinement around 5.625 degrees.
        let tolerance = 1. - (MIN_ANGLE_STEP_DEG as f64).to_radians().cos();
        let refine = tensors.iter().any(|t| {
            let scale = t.iter().fold(0.0_f64, |x, y| x.max(y.abs()));
            let value = |degrees: usize| {
                let (s, c) = (degrees as f64).to_radians().sin_cos();
                t[0] * c * c + t[1] * s * s + 2.0 * t[2] * s * c
            };
            let interpolated = value(a) * (1. - fraction) + value(b) * fraction;
            scale > 1e-12 && (value(m) - interpolated).abs() > scale * tolerance
        });
        if refine {
            split(a, m, tensors, out);
            split(m, b, tensors, out);
        } else {
            out.push((a as f64).to_radians());
        }
    }
    let mut out = vec![];
    for a in (0..180).step_by(INITIAL_ANGLE_STEP_DEG) {
        split(a, (a + INITIAL_ANGLE_STEP_DEG).min(180), &tensors, &mut out);
    }
    out
}
// The axial resultant alone does not classify an eccentrically loaded
// cracked strip. Use the final strain plane for this service action.
fn full_tension(state: ndm::State, h: f64) -> bool {
    state.e > 0.5 * h * state.k.abs()
}

// Negative mirror of the first tensile breakpoint, not a fraction of Rb.
fn ramp_phi3(min_strain: f64, rt: f64, eb: f64) -> f64 {
    let span = 0.6 * rt / eb;
    1.0 + 0.2 * (1.0 + min_strain / span).clamp(0., 1.)
}
fn service_phi3(state: ndm::State, sec: ndm::Section) -> Option<f64> {
    let half = 0.5 * sec.h * state.k.abs();
    if state.e + half <= 0. {
        return None;
    }
    Some(ramp_phi3(state.e - half, sec.rt, sec.eb))
}
#[test]
fn ramp_uses_tensile_breakpoint_for_both_bending_signs() {
    for (_, _, eb, _, rt) in CONCRETE {
        let d = 0.6 * rt / eb;
        for (x, y) in [(-2., 1.), (-1., 1.), (-0.5, 1.1), (0., 1.2), (1., 1.2)] {
            assert!((ramp_phi3(x * d, rt, eb) - y).abs() < 1e-12);
        }
    }
    let sec = Settings {
        concrete: 5,
        ..Default::default()
    }
    .section(300., 48., 48., true);
    for k in [-0.000001, 0.000001] {
        let state = ndm::State {
            e: 0.00015 - 0.0000175,
            k,
            residual: 0.,
        };
        assert!((service_phi3(state, sec).unwrap() - 1.1).abs() < 1e-12);
        let half = 0.5 * sec.h * k.abs();
        for e in [-half - 1e-9, -half] {
            assert_eq!(service_phi3(ndm::State { e, ..state }, sec), None);
        }
        assert_eq!(
            service_phi3(ndm::State { e: half, ..state }, sec),
            Some(1.2)
        );
    }
    for e in [-0.000001, 0.] {
        assert_eq!(
            service_phi3(
                ndm::State {
                    e,
                    k: 0.,
                    residual: 0.
                },
                sec
            ),
            None
        );
    }
}
// Высота зоны положительных деформаций до появления трещины.
// При растяжении обеих граней нейтральная ось вне сечения.
fn tensile_zone(h: f64, pre: ndm::State) -> f64 {
    let half = 0.5 * h * pre.k.abs();
    let low = pre.e - half;
    let high = pre.e + half;
    if high <= 0. {
        0.
    } else if low >= 0. {
        h
    } else {
        h * (high / (high - low))
    }
}

#[test]
fn tensile_zone_tracks_extreme_strains() {
    for sign in [-1., 1.] {
        let depth = |e, k| {
            tensile_zone(
                200.,
                ndm::State {
                    e,
                    k: sign * k,
                    residual: 0.,
                },
            )
        };
        assert_eq!(depth(0.0001, 0.), 200.);
        assert_eq!(depth(0.0001, 1e-14), 200.);
        assert_eq!(depth(0.0001, 0.000001), 200.);
        assert!((depth(-0.00005, 0.000001) - 50.).abs() < 1e-9);
        assert_eq!(depth(0., 0.000001), 100.);
        assert_eq!(depth(-0.0002, 0.000001), 0.);
    }
}
fn row_width(
    diameter: f64,
    h: f64,
    area: f64,
    cover: f64,
    phi3: f64,
    precrack: ndm::State,
    [sigma_crc, sigma]: [f64; 2],
) -> f64 {
    if sigma <= 0. {
        return 0.;
    }
    let xt = tensile_zone(h, precrack);
    let tension_height = xt.max(2. * cover).min(0.5 * h).max(0.);

    let spacing = (0.5 * 1000. * tension_height / (100. * area) * diameter)
        .clamp((10. * diameter).max(100.), (40. * diameter).min(400.));
    let psi = (1. - 0.8 * sigma_crc.max(0.) / sigma).clamp(0.2, 1.);
    0.5 * phi3 * psi * sigma / 200000. * spacing
}
/// Resumable at physical-element boundaries; native and browser use the same steps.
pub struct DesignJob {
    input: Input,
    combined: Vec<Combined>,
    cells: Vec<Cell>,
    progress: Arc<Progress>,
    cancel: Arc<AtomicBool>,
    stage: usize,
    index: usize,
    started: web_time::Instant,
}
impl DesignJob {
    pub fn new(
        input: Input,
        progress: Arc<Progress>,
        cancel: Arc<AtomicBool>,
    ) -> Result<Self, String> {
        input.validate_combination_ids()?;
        let combined = combinations(&input)?;
        let cells = vec![
            Cell {
                warnings: Vec::new(),
                areas: [0.; 4],
                strength_areas: None,
                crack_short: 0.,
                crack_long: 0.,
                crack_ratio: 0.,
                verified: false,
                service_verified: false,
                diagnostic: String::new(),
                governing_strength: 0,
                governing_angle: None,
                governing_crack: 0
            };
            input.display_count
        ];
        ndm::reset_stats();
        Ok(Self {
            input,
            combined,
            cells,
            progress,
            cancel,
            stage: 0,
            index: 0,
            started: web_time::Instant::now(),
        })
    }
    pub fn stage(&self) -> usize {
        self.stage
    }
    /// Returns false only once every stage has completed.
    pub fn step(&mut self) -> Result<bool, String> {
        if self.cancel.load(Ordering::Relaxed) {
            return Err("Подбор отменён".into());
        }
        if self.stage == 3 {
            return Ok(false);
        }
        let stage = self.stage;
        #[cfg(not(target_arch = "wasm32"))]
        let workers = std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .min(8);
        #[cfg(target_arch = "wasm32")]
        let workers = 1;
        let end = (self.index + workers).min(self.input.groups.len());
        let results = std::thread::scope(|scope| {
            let mut handles = vec![];
            let mut immediate = vec![];
            for index in self.index..end {
                let group = &self.input.groups[index];
                let previous = self.cells[group.displays[0]].clone();
                let input = &self.input;
                let combined = &self.combined;
                let work = move || {
                    ndm::reset_stats();
                    let diagnostic = combined.iter().find_map(|c| {
                        c.wall_errors
                            .get(&group.displays[0])
                            .map(|e| format!("Сочетание {} · {e}", c.id))
                    });
                    let result = if let Some(diagnostic) = diagnostic {
                        Cell {
                            diagnostic,
                            ..previous
                        }
                    } else if previous.diagnostic.is_empty() {
                        match input
                            .section_with_validated_ids(index)
                            .and_then(|(shell, d)| shell.stage_cell(&d, previous.clone(), stage))
                        {
                            Ok(cell) => cell,
                            Err(diagnostic) => Cell {
                                diagnostic,
                                service_verified: false,
                                ..previous
                            },
                        }
                    } else {
                        previous
                    };
                    (index, result, ndm::stats())
                };
                if workers == 1 || self.input.groups.len() == 1 {
                    immediate.push(work());
                } else {
                    handles.push(scope.spawn(work));
                }
            }
            // Join every worker, even after an error, so scope cannot rethrow
            // an unobserved panic. Do not publish a partial batch.
            let mut failed = false;
            for handle in handles {
                match handle.join() {
                    Ok(result) => immediate.push(result),
                    Err(_) => failed = true,
                }
            }
            if failed {
                Err("Аварийное завершение потока подбора арматуры".to_owned())
            } else {
                Ok(immediate)
            }
        })?;
        for (index, result, stats) in results {
            {
                let mut total = self.progress.stage_stats[stage].lock().unwrap();
                total.equilibrium_calls += stats.equilibrium_calls;
                total.seed_attempts += stats.seed_attempts;
                total.fallback_calls += stats.fallback_calls;
            }
            let group = &self.input.groups[index];
            for &display in &group.displays {
                self.cells[display] = result.clone();
            }
            self.index += 1;
            self.progress.done[stage].store(self.index, Ordering::Relaxed);
            self.progress.elapsed_ms[stage].store(
                self.started.elapsed().as_millis() as usize,
                Ordering::Relaxed,
            );
        }
        if self.index == self.input.groups.len() {
            self.stage = if stage == 0 {
                // Preserve the wire format of three counters without a dummy step.
                self.progress.done[1].store(self.input.groups.len(), Ordering::Relaxed);
                self.progress.elapsed_ms[1].store(0, Ordering::Relaxed);
                2
            } else {
                3
            };
            self.index = 0;
            self.started = web_time::Instant::now();
            self.progress.stage.store(self.stage, Ordering::Relaxed);
            ndm::reset_stats();
        }
        Ok(true)
    }
    pub fn finish(self) -> Output {
        let errors = self
            .input
            .groups
            .iter()
            .filter_map(|g| {
                let c = &self.cells[g.displays[0]];
                (!c.verified || !c.service_verified).then(|| (g.id, c.diagnostic.clone()))
            })
            .collect();
        Output {
            cells: self.cells,
            physical_count: self.input.groups.len(),
            errors,
            wall_displays: self
                .input
                .groups
                .iter()
                .filter_map(|group| Some((group.wall?.surface, group.displays[0])))
                .collect(),
        }
    }
}
pub fn run(
    input: Input,
    progress: Arc<Progress>,
    cancel: Arc<AtomicBool>,
) -> Result<Output, String> {
    let mut job = DesignJob::new(input, progress, cancel)?;
    while job.step()? {}
    Ok(job.finish())
}
#[derive(serde::Serialize, serde::Deserialize)]
pub struct Snapshot {
    stage: usize,
    done: [usize; 3],
    elapsed_ms: [usize; 3],
    unchanged: usize,
    corrected: usize,
    #[serde(default)]
    crack_phase: usize,
}
impl Snapshot {
    pub fn read(p: &Progress) -> Self {
        Self {
            stage: p.stage.load(Ordering::Relaxed),
            done: std::array::from_fn(|i| p.done[i].load(Ordering::Relaxed)),
            elapsed_ms: std::array::from_fn(|i| p.elapsed_ms[i].load(Ordering::Relaxed)),
            unchanged: p.unchanged.load(Ordering::Relaxed),
            corrected: p.corrected.load(Ordering::Relaxed),
            crack_phase: p.crack_phase.load(Ordering::Relaxed),
        }
    }
    pub fn apply(&self, p: &Progress) {
        p.stage.store(self.stage, Ordering::Relaxed);
        for i in 0..3 {
            p.done[i].store(self.done[i], Ordering::Relaxed);
            p.elapsed_ms[i].store(self.elapsed_ms[i], Ordering::Relaxed);
        }
        p.unchanged.store(self.unchanged, Ordering::Relaxed);
        p.corrected.store(self.corrected, Ordering::Relaxed);
        p.crack_phase.store(self.crack_phase, Ordering::Relaxed);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn test_combination(gamma_f: f64, gamma_l: f64) -> Combination {
        Combination {
            id: 1,
            design: vec![(1, 1.)],
            design_long: vec![(1, gamma_l)],
            normative: vec![(1, 1. / gamma_f)],
            normative_long: vec![(1, gamma_l / gamma_f)],
        }
    }

    #[test]
    fn capra_angles_start_at_fifteen_and_reach_one_degree_near_rotated_extrema() {
        let group = Group {
            id: 1,
            displays: vec![0],
            h: 200.,
            settings: Settings::default(),
            wall: None,
        };
        let constant = Forces {
            n: [100., 100., 0.],
            m: [20., 20., 0.],
        };
        let mut combined = [Combined {
            id: 1,
            design: vec![constant],
            design_long: vec![constant],
            norm: vec![constant],
            long: vec![constant],
            reverse: Default::default(),
            wall_errors: Default::default(),
        }];
        assert_eq!(
            adaptive_angles(&group, &combined),
            (0..180)
                .step_by(15)
                .map(|angle| (angle as f64).to_radians())
                .collect::<Vec<_>>()
        );
        // A rotated uniaxial moment has a known maximum away from the seed grid.
        // Every action source, including reversed wall moments, must refine it.
        let axis = 13.4_f64.to_radians();
        let (s, c) = axis.sin_cos();
        let moment = Forces {
            n: [0.; 3],
            m: [20. * c * c, 20. * s * s, 20. * s * c],
        };
        for source in 0..5 {
            let row = &mut combined[0];
            row.design[0] = constant;
            row.design_long[0] = constant;
            row.norm[0] = constant;
            row.long[0] = constant;
            row.reverse.clear();
            match source {
                0 => row.design[0] = moment,
                1 => row.design_long[0] = moment,
                2 => row.norm[0] = moment,
                3 => row.long[0] = moment,
                _ => {
                    row.reverse.insert(0, [Some(moment), None]);
                }
            }
            let angles = adaptive_angles(&group, &combined);
            assert_eq!(angles, adaptive_angles(&group, &combined));
            assert_eq!(angles[0], 0.);
            assert!(angles.iter().all(|a| {
                let degrees = a.to_degrees();
                (0. ..180.).contains(&degrees) && (degrees - degrees.round()).abs() < 1e-10
            }));
            let mut gaps: Vec<_> = angles
                .windows(2)
                .map(|pair| (pair[1] - pair[0]).to_degrees())
                .collect();
            gaps.push((std::f64::consts::PI - angles.last().unwrap()).to_degrees());
            assert!(gaps
                .iter()
                .all(|gap| *gap >= 1. - 1e-10 && *gap <= 15. + 1e-10));
            assert!(gaps.iter().any(|gap| (*gap - 1.).abs() < 1e-10));
            let maximum = angles
                .iter()
                .map(|angle| moment.angle(*angle)[1])
                .fold(0., f64::max);
            assert!(20. - maximum <= 20. * 0.5_f64.to_radians().sin().powi(2));
        }
    }

    #[test]
    fn ndm_checks_allowed_steel_when_the_proposal_growth_stalls_in_compression() {
        let load = test_combination(1., 1.);
        let group = Group {
            id: 1,
            displays: vec![0],
            h: 200.,
            settings: Settings {
                concrete: 3,
                ..Default::default()
            },
            wall: None,
        };
        let input = Input {
            method: Method::Ndm,
            groups: vec![group],
            cases: BTreeMap::from([(
                1,
                vec![Forces {
                    n: [0., -5600., 0.],
                    m: [0.; 3],
                }],
            )]),
            combinations: vec![load],
            display_count: 1,
            nonlinear_offset: None,
            second_order: Some(false),
        };
        let mut job =
            DesignJob::new(input, Arc::default(), Arc::new(AtomicBool::new(false))).unwrap();
        job.step().unwrap();
        let cell = &job.cells[0];
        assert!(cell.verified, "{}", cell.diagnostic);
        assert!(cell.areas[2] > 25. && cell.areas[2] < 200.);
    }

    #[test]
    fn wall_slenderness_envelopes_accidental_eccentricity_and_reports_instability() {
        let wall = Wall {
            surface: 0,
            height_m: 3.,
            effective_m: 3.,
        };
        let group = Group {
            id: 1,
            displays: vec![0],
            h: 200.,
            settings: Settings {
                asby: 35.,
                ..Default::default()
            },
            wall: Some(wall),
        };
        let compression = Forces {
            n: [2., -1000., 4.],
            m: [8., 0., 6.],
        };
        let (a, b) = wall
            .moments(&group, compression, compression, false)
            .unwrap();
        // B25, e = 10 mm, phi_l = 2, delta_e = 0.15 and concrete-only D.
        // For a 200 mm strip and l0 = 3 m, Ncr = 3655.41 kN/m.
        assert!((a.m[1] - 13.7658981569).abs() < 1e-9);
        assert_eq!(b.unwrap().m[1], -a.m[1]);
        assert_eq!(a.n, compression.n);
        assert_eq!([a.m[0], a.m[2]], [8., 6.]);
        let (tangent, _) = wall
            .moments(&group, compression, compression, true)
            .unwrap();
        assert_eq!(tangent.m[1], 10.);
        let signed = Forces {
            m: [8., -30., 6.],
            ..compression
        };
        let (a, b) = wall.moments(&group, signed, signed, false).unwrap();
        assert!(a.m[1] < -30.);
        assert!(b.is_none());
        let tension = Forces {
            n: [2., 1000., 4.],
            ..compression
        };
        assert_eq!(
            wall.moments(&group, tension, tension, false).unwrap().0.m,
            tension.m
        );
        let excessive = Forces {
            n: [0., -1e6, 0.],
            ..compression
        };
        assert!(wall
            .moments(&group, excessive, excessive, false)
            .unwrap_err()
            .contains("Ncr"));
    }

    #[test]
    fn ndm_default_has_no_duplicate_strength_check() {
        assert!(Method::default() == Method::Ndm);
        let previous: Method = serde_json::from_str(r#""Ml""#).unwrap();
        assert_eq!(serde_json::to_string(&previous).unwrap(), r#""Ndm""#);
        let load = test_combination(1.1, 0.4);
        let input = Input {
            method: Method::Ndm,
            groups: (0..2)
                .map(|i| Group {
                    id: i as u64 + 1,
                    displays: vec![i],
                    h: 200.,
                    settings: Settings::default(),
                    wall: None,
                })
                .collect(),
            cases: BTreeMap::from([(
                1,
                vec![
                    Forces {
                        n: [0.; 3],
                        m: [20., 0., 0.],
                    },
                    Forces {
                        n: [0.; 3],
                        m: [1e6, 0., 0.],
                    },
                ],
            )]),
            combinations: vec![load],
            display_count: 2,
            nonlinear_offset: None,
            second_order: Some(false),
        };
        let mut legacy = serde_json::to_value(&input).unwrap();
        legacy.as_object_mut().unwrap().remove("method");
        legacy["groups"][0]["settings"]
            .as_object_mut()
            .unwrap()
            .remove("maximum_percent");
        assert!(serde_json::from_value::<Input>(legacy).unwrap().method == Method::Ndm);
        let mut limited = input.clone();
        limited.groups[0].settings.maximum_percent = Some(1.);
        limited.groups[1].settings.maximum_percent = Some(0.1);
        limited.cases.get_mut(&1).unwrap()[1] = Forces {
            n: [300., 0., 0.],
            m: [0.; 3],
        };
        let progress = Arc::new(Progress::default());
        let output = run(input, progress.clone(), Arc::new(AtomicBool::new(false))).unwrap();
        assert!(
            output.cells[0].verified && output.cells[0].service_verified,
            "{:?}",
            output.errors
        );
        assert_eq!(progress.stage_stats[1].lock().unwrap().equilibrium_calls, 0);
        assert!(progress.stage_stats[0].lock().unwrap().equilibrium_calls > 0);
        assert!(!output.cells[1].verified);
        assert_eq!(output.errors.len(), 1);
        assert_eq!(output.errors[0].0, 2);
        assert!(output.errors[0].1.contains("при пределе 100 см²/м"));
        let result = run(
            limited,
            Arc::new(Progress::default()),
            Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        assert!(result.cells[0].service_verified);
        assert!(result.cells[0].areas.iter().all(|&area| area <= 20.));
        assert!(!result.cells[1].verified);
        assert!(result.errors[0].1.contains("при пределе 2 см²/м"));
    }
    fn batch_fixture() -> Input {
        Input {
            method: Method::Ndm,
            groups: (0..3)
                .map(|i| Group {
                    id: i as u64 + 1,
                    displays: vec![i],
                    h: 200.,
                    settings: Settings::default(),
                    wall: None,
                })
                .collect(),
            cases: BTreeMap::from([(
                1,
                vec![
                    Forces {
                        n: [0.; 3],
                        m: [20., 0., 0.]
                    };
                    3
                ],
            )]),
            combinations: vec![test_combination(1., 1.)],
            display_count: 3,
            nonlinear_offset: None,
            second_order: Some(false),
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn workers_stop_during_design_and_restart_in_order() {
        let cancel = Arc::new(AtomicBool::new(false));
        let progress = Arc::new(Progress::default());
        let mut job = DesignJob::new(batch_fixture(), progress.clone(), cancel.clone()).unwrap();
        let gate = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            scope.spawn(|| {
                gate.wait();
                cancel.store(true, Ordering::Release);
                gate.wait();
            });
            let err = job
                .pooled_with(1, |i, stage| {
                    if i == 1 && stage == 0 {
                        gate.wait();
                        gate.wait();
                    }
                })
                .unwrap_err();
            assert!(err.contains("отмен"));
        });
        assert_ne!(job.stage, 3);
        assert_eq!(progress.done[2].load(Ordering::Relaxed), 0);
        #[cfg(panic = "unwind")]
        {
            let mut job = DesignJob::new(batch_fixture(), Arc::default(), Arc::default()).unwrap();
            let err = job
                .pooled_with(2, |i, stage| assert_ne!((i, stage), (1, 2)))
                .unwrap_err();
            assert!(err.contains("Аварийное"), "{err}");
            assert_ne!(job.stage, 3);
        }
        let base = run(batch_fixture(), Arc::default(), Arc::default()).unwrap();
        for n in [1, 2, 8] {
            let result =
                run_with_workers(batch_fixture(), Arc::default(), Arc::default(), n).unwrap();
            assert_eq!(
                serde_json::to_value(result.cells).unwrap(),
                serde_json::to_value(&base.cells).unwrap()
            );
        }
    }
    #[test]
    fn resumable_design_matches_batch_and_observes_cancel_between_elements() {
        let batch = run(
            batch_fixture(),
            Arc::default(),
            Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        let wire = serde_json::to_string(&batch_fixture()).unwrap();
        let transported: Input = serde_json::from_str(&wire).unwrap();
        let transport_result = run(
            transported,
            Arc::default(),
            Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        let transport_json = serde_json::to_string(&transport_result).unwrap();
        let transport_result: Output = serde_json::from_str(&transport_json).unwrap();
        for (a, b) in transport_result.cells.iter().zip(&batch.cells) {
            assert_eq!(a.areas, b.areas);
            assert!((a.crack_short - b.crack_short).abs() < 1e-10);
            assert!((a.crack_long - b.crack_long).abs() < 1e-10);
        }

        let progress = Arc::new(Progress::default());
        let cancel = Arc::new(AtomicBool::new(false));
        let mut job = DesignJob::new(batch_fixture(), progress.clone(), cancel.clone()).unwrap();
        assert!(job.step().unwrap());
        assert!((1..=3).contains(&progress.done[0].load(Ordering::Relaxed)));
        assert_eq!(
            progress.done[1].load(Ordering::Relaxed),
            if progress.done[0].load(Ordering::Relaxed) == 3 {
                3
            } else {
                0
            }
        );
        while job.step().unwrap() {}
        let resumed = job.finish();
        assert_eq!(resumed.errors, batch.errors);
        for (a, b) in resumed.cells.iter().zip(&batch.cells) {
            assert_eq!(a.areas, b.areas);
            assert_eq!(a.crack_short, b.crack_short);
            assert_eq!(a.crack_long, b.crack_long);
        }
        assert_eq!(progress.stage.load(Ordering::Relaxed), 3);
        let snapshot = serde_json::to_string(&Snapshot::read(&progress)).unwrap();
        let received: Snapshot = serde_json::from_str(&snapshot).unwrap();
        let remote = Progress::default();
        received.apply(&remote);
        assert_eq!(
            serde_json::to_string(&Snapshot::read(&remote)).unwrap(),
            snapshot
        );

        for stage in &progress.done {
            assert_eq!(stage.load(Ordering::Relaxed), 3);
        }
        let mut job = DesignJob::new(batch_fixture(), Arc::default(), cancel.clone()).unwrap();
        job.step().unwrap();
        cancel.store(true, Ordering::Relaxed);
        assert!(job.step().is_err());
        assert!(job.index <= 3);
    }
    #[test]
    fn service_increase_retains_strength_areas_in_output() {
        let settings = Settings {
            acrcl: 0.025,
            acrcsh: 0.035,
            ..Settings::default()
        };
        let moment = |m| Forces {
            n: [0.; 3],
            m: [m, 0., 0.],
        };
        let d = [Demand {
            id: 1,
            design: moment(20.),
            design_long: moment(8.),
            normative: moment(18.),
            normative_long: moment(7.),
        }];
        let shell = Shell::plate(200., settings);
        let uls = shell.strength_proposal(&d).unwrap();
        let sls = shell.design(&d).unwrap();
        assert!(shell.check(&d, sls.areas).unwrap().passed());
        assert!(sls.service_verified, "{}", sls.diagnostic);
        assert!(sls.verified);
        assert!(sls.crack_long <= settings.acrcl * (1. + 1e-8));
        assert!(sls.crack_short <= settings.acrcsh * (1. + 1e-8));
        assert_eq!(sls.strength_areas, Some(uls.areas));
        let output = Output {
            cells: vec![sls.clone()],
            physical_count: 1,
            errors: vec![],
            wall_displays: Default::default(),
        };
        for field in 26..=29 {
            let full = output.value_for(field, 0, AreaView::Total);
            let strength = output.value_for(field, 0, AreaView::Strength);
            let crack = output.value_for(field, 0, AreaView::CrackIncrement);
            assert!((full - strength - crack).abs() < 1e-10);
            assert_eq!(strength, uls.areas[field - 26]);
        }
        let restored: Output =
            serde_json::from_slice(&serde_json::to_vec(&output).unwrap()).unwrap();
        assert_eq!(restored.cells[0].strength_areas, Some(uls.areas));
        assert!(sls.areas[0] > uls.areas[0]);
        assert_eq!(sls.areas[1], uls.areas[1]);
        assert_eq!(sls.areas[3], uls.areas[3]);
    }
    #[test]
    fn batch_design_checks_both_layers_and_service_results_on_physical_element() {
        let load = test_combination(1.1, 0.4);
        let input = Input {
            method: Method::Ndm,
            groups: vec![Group {
                id: 10,
                displays: vec![0, 1],
                h: 200.,
                settings: Settings::default(),
                wall: None,
            }],
            cases: BTreeMap::from([(
                1,
                vec![
                    Forces {
                        n: [0.; 3],
                        m: [20., 0., 0.]
                    };
                    2
                ],
            )]),
            combinations: vec![load],
            display_count: 2,
            nonlinear_offset: None,
            second_order: Some(false),
        };
        let result = run(
            input,
            Arc::new(Progress::default()),
            Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        let cell = &result.cells[0];
        assert!(cell.verified, "{}", cell.diagnostic);
        assert!(cell.service_verified, "{}", cell.diagnostic);
        assert!(cell.areas[0] > cell.areas[1]);
        assert!(cell.areas.iter().all(|v| v.is_finite() && *v >= 2.));
        assert_eq!(result.cells[0].areas, result.cells[1].areas);
        assert!(cell.crack_short.is_finite() && cell.crack_short >= 0.);
        assert!(cell.crack_long.is_finite() && cell.crack_long >= 0.);
        assert_eq!(result.physical_count, 1);
        // Both strength variants are checked independently, including reduced Rb.
        for (load, duration) in [
            ([0., 20.], Duration::Short),
            ([0., 8.], Duration::Sustained),
        ] {
            let (areas, cover) = directional(cell.areas, Settings::default(), 0.);
            let mut section = Settings::default().section(200., cover[0], cover[1], false);
            duration.apply(&mut section, ConcreteFactors::default());
            assert!(section.equilibrium(load, areas, false, None).is_some());
        }
    }
}

mod strain;

/// Пакетный подбор с одним пулом на обе стадии. Число работников задаёт вызывающий код.
#[cfg(not(target_arch = "wasm32"))]
pub fn run_with_workers(
    input: Input,
    progress: Arc<Progress>,
    cancel: Arc<AtomicBool>,
    workers: usize,
) -> Result<Output, String> {
    if workers == 0 {
        return Err("Не задано число рабочих потоков".into());
    }
    let mut job = DesignJob::new(input, progress, cancel)?;
    job.pooled(workers)?;
    Ok(job.finish())
}

#[cfg(not(target_arch = "wasm32"))]
impl DesignJob {
    // All workers live across both phases. Only the coordinator writes cells.
    fn pooled(&mut self, workers: usize) -> Result<(), String> {
        self.pooled_with(workers, |_, _| {})
    }

    fn pooled_with(
        &mut self,
        workers: usize,
        before: impl Fn(usize, usize) + Sync,
    ) -> Result<(), String> {
        use std::sync::{mpsc, Mutex};
        let Self {
            input,
            combined,
            cells,
            progress,
            cancel,
            ..
        } = self;
        let input = &*input;
        let combined = &*combined;
        let cancel = &*cancel;
        let count = input.groups.len();
        let context = layered::current_displacement();
        std::thread::scope(|scope| {
            let (work, queue) = mpsc::channel::<(usize, usize, Cell)>();
            let queue = Arc::new(Mutex::new(queue));
            let (report, done) = mpsc::channel();
            for _ in 0..workers.min(count) {
                let queue = queue.clone();
                let report = report.clone();
                let before = &before;
                std::thread::Builder::new()
                    .spawn_scoped(scope, move || {
                        layered::displacement(context);
                        loop {
                            let task = queue.lock().unwrap_or_else(|e| e.into_inner()).recv();
                            let Ok((index, stage, previous)) = task else {
                                break;
                            };
                            let job =
                                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                    if cancel.load(Ordering::Relaxed) {
                                        return Err("Подбор отменён");
                                    }
                                    before(index, stage);
                                    ndm::reset_stats();
                                    let group = &input.groups[index];
                                    let i = group.displays[0];
                                    let diagnostic = combined.iter().find_map(|c| {
                                        c.wall_errors
                                            .get(&i)
                                            .map(|e| format!("Сочетание {} · {e}", c.id))
                                    });
                                    let cell = if let Some(diagnostic) = diagnostic {
                                        Cell {
                                            diagnostic,
                                            ..previous
                                        }
                                    } else if previous.diagnostic.is_empty() {
                                        match input.section_with_validated_ids(index).and_then(
                                            |(shell, d)| {
                                                shell.stage_cell(&d, previous.clone(), stage)
                                            },
                                        ) {
                                            Ok(cell) => cell,
                                            Err(diagnostic) => Cell {
                                                diagnostic,
                                                service_verified: false,
                                                ..previous
                                            },
                                        }
                                    } else {
                                        previous
                                    };
                                    Ok((index, cell, ndm::stats()))
                                }))
                                .unwrap_or(Err("Аварийное завершение потока подбора арматуры"));
                            let stop = job.is_err();
                            if report.send(job).is_err() || stop {
                                break;
                            }
                        }
                    })
                    .map_err(|e| format!("Не удалось создать поток подбора. {e}"))?;
            }
            drop(report);
            drop(queue);
            let lost = "Потерян рабочий поток";
            for stage in [0, 2] {
                let started = web_time::Instant::now();
                progress.stage.store(stage, Ordering::Relaxed);
                for (i, g) in input.groups.iter().enumerate() {
                    if cancel.load(Ordering::Relaxed) {
                        return Err("Подбор отменён".into());
                    }
                    work.send((i, stage, cells[g.displays[0]].clone()))
                        .map_err(|_| lost)?;
                }
                for n in 1..=count {
                    let (i, value, stats) = done.recv().map_err(|_| lost)??;
                    if cancel.load(Ordering::Relaxed) {
                        return Err("Подбор отменён".into());
                    }
                    for &d in &input.groups[i].displays {
                        cells[d] = value.clone()
                    }
                    let mut total = progress.stage_stats[stage].lock().unwrap();
                    total.equilibrium_calls += stats.equilibrium_calls;
                    total.seed_attempts += stats.seed_attempts;
                    total.fallback_calls += stats.fallback_calls;
                    progress.done[stage].store(n, Ordering::Relaxed);
                    progress.elapsed_ms[stage]
                        .store(started.elapsed().as_millis() as usize, Ordering::Relaxed);
                }
                if stage == 0 {
                    progress.done[1].store(count, Ordering::Relaxed);
                    progress.elapsed_ms[1].store(0, Ordering::Relaxed);
                }
            }
            progress.stage.store(3, Ordering::Relaxed);
            self.stage = 3;
            Ok(())
        })
    }
}
