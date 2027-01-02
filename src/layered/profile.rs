//! Optional per-worker counters. Timed scopes include nested work.
use std::{cell::Cell, collections::BTreeMap, time::Instant};
#[derive(Clone, Copy)]
pub enum Item {
    UlsStepLimit,
    UlsStepStall,
    SlsStepLimit,
    SlsStepStall,
    SlsInvalid,
    WarmExtraSteps,
    WarmLateHit,
    WarmExactEarly,
    WarmExactLate,
    WarmExactHit,
    WarmExactFallback,
    WarmZero,
    BeyondTen,
    Hit11To14,
    Hit15To20,
    BeyondFourteen,
    ExtraCorrections,
    SlsRayTry,
    SlsRayHit,
    SlsRayStep,
    SlsWarmTry,
    SlsWarmHit,
    SlsAfterHit,
    SlsAppliedHit,
    SlsPredict,
    SlsPredicted,
    SlsRetry,
    SlsBorder,
    SlsPredictNs,
    GridScan,
    FastReject,

    ExactSingular,
    ExactOversize,
    ExactRejected,
    ExactExtra,
    ExactNoStep,
    ExactProbes,
    ExactReduced,
    FastStall,
    Interp,
    InterpSkip,
    TrialLines,
    TrialDiff,
    TrialLate,
    TrialComplete,

    RayWork,
    RayBracket,
    RayJump,
    RayJumpHit,
    RayNewton,
    ForwardNewton,
    ForwardSteps,
    RayPredict,
    RayRetry,
    RayReuse,
    RayLimited,
    RayGrowth,
    LimitTry,
    LimitStep,
    LimitHit,
    Plateau,
    PlateauHit,
    Prediction,
    PredictionNs,
    Predicted,
    BadMatrix,
    NoImprovement,
    Matrices,
    PredictedAccepted,
    Guarded,
    Joint,
    JointNs,
    Plane,
    JointFallback,
    ExactTry,
    ExactHit,
    ExactNs,
    TrialFast,
    Pending,
    PendingNs,
    RayFailed,
    RayBorder,
    RayConfirmed,
    RayAtLoad,
    TrialFallback,
    DesignRetry,
    FinalCold,
    WarmTry,
    WarmNs,
    WarmAccepted,
    WarmExceeded,
    WarmStalled,
    WarmRetry,
    Angles,
    Backup,
    BackupNs,
    Build,
    BuildNs,
    Check,
    CheckNs,
    Continue,
    ContinueNs,
    ContinueSteps,
    Diff,
    DiffNs,
    Direction,
    DirectionNs,
    DirectionSteps,
    Early,
    ExchangeHit,
    ExchangeTrials,
    Fine,
    Hit,
    Independent,
    IndependentNs,
    Late,
    Limit,
    LimitNs,
    Line,
    Linear,
    Onset,
    OnsetNs,
    Predict,
    Prepare,
    PrepareNs,
    Reduce,
    ReduceNs,
    ReduceTrials,
    Refine,
    RefineNs,
    Rejected,
    Report,
    ReportNs,
    Responses,
    Search,
    SearchNs,
    Service,
    ServiceNs,
    SlsLayout,
    SlsLayoutNs,
    Starts,
    Steps,
    Strength,
    StrengthNs,
    Success,
    Tangents,
    Trace,
    TraceNs,
    Tracking,
    TrackingNs,
    Trials,
    Wall,
    WallNs,
}
pub use Item::*;
const NAMES: &[&str] = &[
    "UlsStepLimit",
    "UlsStepStall",
    "SlsStepLimit",
    "SlsStepStall",
    "SlsInvalid",
    "WarmExtraSteps",
    "WarmLateHit",
    "WarmExactEarly",
    "WarmExactLate",
    "WarmExactHit",
    "WarmExactFallback",
    "WarmZero",
    "BeyondTen",
    "Hit11To14",
    "Hit15To20",
    "BeyondFourteen",
    "ExtraCorrections",
    "SlsRayTry",
    "SlsRayHit",
    "SlsRayStep",
    "SlsWarmTry",
    "SlsWarmHit",
    "SlsAfterHit",
    "SlsAppliedHit",
    "SlsPredict",
    "SlsPredicted",
    "SlsRetry",
    "SlsBorder",
    "SlsPredictNs",
    "GridScan",
    "FastReject",
    "ExactSingular",
    "ExactOversize",
    "ExactRejected",
    "ExactExtra",
    "ExactNoStep",
    "ExactProbes",
    "ExactReduced",
    "FastStall",
    "Interp",
    "InterpSkip",
    "TrialLines",
    "TrialDiff",
    "TrialLate",
    "TrialComplete",
    "RayWork",
    "RayBracket",
    "RayJump",
    "RayJumpHit",
    "RayNewton",
    "ForwardNewton",
    "ForwardSteps",
    "RayPredict",
    "RayRetry",
    "RayReuse",
    "RayLimited",
    "RayGrowth",
    "LimitTry",
    "LimitStep",
    "LimitHit",
    "Plateau",
    "PlateauHit",
    "Prediction",
    "PredictionNs",
    "Predicted",
    "BadMatrix",
    "NoImprovement",
    "Matrices",
    "PredictedAccepted",
    "Guarded",
    "Joint",
    "JointNs",
    "Plane",
    "JointFallback",
    "ExactTry",
    "ExactHit",
    "ExactNs",
    "TrialFast",
    "Pending",
    "PendingNs",
    "RayFailed",
    "RayBorder",
    "RayConfirmed",
    "RayAtLoad",
    "TrialFallback",
    "DesignRetry",
    "FinalCold",
    "WarmTry",
    "WarmNs",
    "WarmAccepted",
    "WarmExceeded",
    "WarmStalled",
    "WarmRetry",
    "Angles",
    "Backup",
    "BackupNs",
    "Build",
    "BuildNs",
    "Check",
    "CheckNs",
    "Continue",
    "ContinueNs",
    "ContinueSteps",
    "Diff",
    "DiffNs",
    "Direction",
    "DirectionNs",
    "DirectionSteps",
    "Early",
    "ExchangeHit",
    "ExchangeTrials",
    "Fine",
    "Hit",
    "Independent",
    "IndependentNs",
    "Late",
    "Limit",
    "LimitNs",
    "Line",
    "Linear",
    "Onset",
    "OnsetNs",
    "Predict",
    "Prepare",
    "PrepareNs",
    "Reduce",
    "ReduceNs",
    "ReduceTrials",
    "Refine",
    "RefineNs",
    "Rejected",
    "Report",
    "ReportNs",
    "Responses",
    "Search",
    "SearchNs",
    "Service",
    "ServiceNs",
    "SlsLayout",
    "SlsLayoutNs",
    "Starts",
    "Steps",
    "Strength",
    "StrengthNs",
    "Success",
    "Tangents",
    "Trace",
    "TraceNs",
    "Tracking",
    "TrackingNs",
    "Trials",
    "Wall",
    "WallNs",
];
thread_local! {
    static DATA: [Cell<u64>;NAMES.len()]=const{ [const{Cell::new(0)};NAMES.len()] };
}
#[inline]
fn add(k: Item, n: u64) {
    if cfg!(feature = "profile") {
        DATA.with(|a| {
            let v = &a[k as usize];
            v.set(v.get() + n);
        });
    }
}
#[inline]
pub fn bump(k: Item) {
    add(k, 1)
}
pub struct Guard(Item, Option<Instant>);
impl Drop for Guard {
    #[inline]
    fn drop(&mut self) {
        if let Some(t) = self.1 {
            add(self.0, t.elapsed().as_nanos() as u64);
        }
    }
}
#[inline]
pub fn span(k: Item) -> Guard {
    Guard(k, cfg!(feature = "profile").then(Instant::now))
}
pub fn reset() {
    DATA.with(|a| {
        for c in a {
            c.set(0)
        }
    })
}
pub fn snapshot() -> BTreeMap<&'static str, u64> {
    DATA.with(|a| NAMES.iter().copied().zip(a.iter().map(Cell::get)).collect())
}

// Diagnostic replay for a single element, activated by the benchmark only.
thread_local! {static AUDIT:Cell<bool>=const{Cell::new(false)};}
pub fn set_audit(on: bool) {
    AUDIT.set(on)
}
pub(crate) fn audit_enabled() -> bool {
    AUDIT.get()
}

// Count nested Newton iterations without a clock call per iteration.
pub(super) fn steps() -> u64 {
    if cfg!(feature = "profile") {
        DATA.with(|a| a[Steps as usize].get())
    } else {
        0
    }
}
pub(super) struct TraceSteps(u64);
pub(super) fn trace_steps() -> TraceSteps {
    TraceSteps(steps())
}
impl Drop for TraceSteps {
    fn drop(&mut self) {
        add(RayNewton, steps() - self.0);
    }
}
pub(super) fn forward_steps(before: u64) {
    add(ForwardNewton, steps() - before);
}

// Experimental controls, local to the benchmark worker.
thread_local! { static SEARCH:Cell<bool>=const{Cell::new(true)}; }
pub fn newton_search(enabled: bool) {
    SEARCH.set(enabled);
}
pub(crate) fn joint_search() -> bool {
    SEARCH.get()
}

// Experimental controls, per worker. Joint is the reference behavior.
thread_local! { static FAST_SLS: Cell<bool> = const { Cell::new(true) }; }
pub fn set_fast_sls(enabled: bool) -> bool {
    FAST_SLS.replace(enabled)
}
pub(crate) fn fast_sls() -> bool {
    FAST_SLS.get()
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ServiceStart {
    Cold,
    Reuse,
    Predict5,
    #[default]
    Predict,
}
thread_local! { static SLS_START: Cell<ServiceStart> = Cell::new(ServiceStart::default()); }
pub fn service_start(mode: ServiceStart) -> ServiceStart {
    SLS_START.replace(mode)
}
pub(crate) fn start_mode() -> ServiceStart {
    SLS_START.get()
}

pub(crate) fn sls_analytic() -> bool {
    matches!(start_mode(), ServiceStart::Predict5 | ServiceStart::Predict)
}

thread_local! { static ULS_TEN: Cell<bool> = const { Cell::new(true) }; }
pub fn uls_ten(enabled: bool) -> bool {
    ULS_TEN.replace(enabled)
}
pub(crate) fn ten_steps() -> bool {
    ULS_TEN.get()
}

// Experimental controls for warm trials only. The cold verifier is unchanged.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum WarmMode {
    Ten,
    Twenty,
    Late,
    #[default]
    Analytic,
}
thread_local! { static WARM_MODE: Cell<WarmMode> = const { Cell::new(WarmMode::Analytic) }; }
pub fn set_warm_mode(mode: WarmMode) {
    WARM_MODE.set(mode);
}
pub(crate) fn warm_mode() -> WarmMode {
    WARM_MODE.get()
}
pub(crate) fn twenty_steps() -> bool {
    warm_mode() != WarmMode::Ten
}

#[cfg(test)]
mod defaults {
    use super::*;
    #[test]
    fn new_worker_uses_analytic_defaults_independently_of_parent() {
        let saved = service_start(ServiceStart::Cold);
        let ten = uls_ten(false);
        set_warm_mode(WarmMode::Ten);
        let child = std::thread::spawn(|| {
            (
                start_mode(),
                sls_analytic(),
                ten_steps(),
                joint_search(),
                fast_sls(),
                warm_mode(),
            )
        })
        .join()
        .unwrap();
        assert_eq!(
            child,
            (
                ServiceStart::Predict,
                true,
                true,
                true,
                true,
                WarmMode::Analytic
            )
        );
        assert_eq!(start_mode(), ServiceStart::Cold);
        assert!(!ten_steps());
        service_start(saved);
        uls_ten(ten);
        set_warm_mode(WarmMode::default());
    }
}
