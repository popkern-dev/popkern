//! The remediation a boolean failure suggests (split from `error.rs`
//! under the 500-line file cap).

use super::BoolError;

/// A suggested fix for a boolean operation failure.
#[derive(Debug, Clone)]
pub struct Remediation {
    /// What action to take.
    pub action: RemediationAction,
    /// Which tolerance parameter to adjust, if applicable.
    pub parameter: Option<String>,
    /// Suggested new value, if applicable.
    pub value: Option<f64>,
    /// Why this might help.
    pub rationale: String,
}

/// A boolean's error with what may cure it.
#[derive(Debug)]
pub struct RemediatedError {
    /// The error.
    pub error: BoolError,
    /// The hint.
    pub hint: Remediation,
}

impl From<popkern_core::error::CoreError> for RemediatedError {
    fn from(e: popkern_core::error::CoreError) -> Self {
        let error = BoolError::from(e);
        let hint = error.remediation_hint();
        Self { error, hint }
    }
}

/// Context a caller can provide to [`BoolError::remediation_hint_with_context`]
/// so the hint can reference specific tolerance values and avoid
/// looping suggestions (§13.4 acceptance criterion — "cross-reference
/// with the existing perturbation fallback so suggestions don't loop").
#[derive(Debug, Clone, Copy, Default)]
pub struct RemediationContext<'a> {
    /// The tolerance that produced the failure. When set, tolerance-
    /// adjusting remediations include a specific suggested `value`
    /// computed from the current setting (e.g. `linear * 10`).
    pub tolerance: Option<&'a popkern_core::tolerance::Tolerance>,
    /// True when perturbation has already been attempted for this
    /// operation and returned another error. Suppresses
    /// `RetryWithPerturbation` suggestions so callers don't loop.
    pub perturbation_attempted: bool,
    /// The widest gap between faces of the operands that nearly touch
    /// ([`crate::gap_to_close`]), when there is one: the hint is then to
    /// close it.
    pub gap: Option<f64>,
}

/// Possible remediation actions suggested by the engine.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RemediationAction {
    /// Increase a tolerance parameter.
    IncreaseTolerance,
    /// Decrease a tolerance parameter.
    DecreaseTolerance,
    /// Heal the input geometry before retrying.
    HealInput,
    /// Ask for a looser fit ([`crate::Fit::Within`]) of at least the
    /// distance given: faces of the two bodies nearly touch.
    LooserFit,
    /// Simplify the input geometry.
    SimplifyGeometry,
    /// Retry with geometric perturbation.
    RetryWithPerturbation,
    /// The requested operation is not applicable (e.g. attempting a
    /// boolean on disjoint bodies with no intersection). No action
    /// is needed — the caller should recognise the no-op.
    NoAction,
    /// Split the operation into smaller parts, or run the caller's
    /// own pre-check to identify problematic face pairs before
    /// retrying.
    Precheck,
}

impl Remediation {
    /// Construct a remediation with an action and rationale and no
    /// tolerance-parameter metadata.
    pub fn new(action: RemediationAction, rationale: impl Into<String>) -> Self {
        Self {
            action,
            parameter: None,
            value: None,
            rationale: rationale.into(),
        }
    }

    /// Construct a tolerance-adjusting remediation that suggests
    /// `new_value` for `parameter`.
    pub fn adjust_tolerance(
        action: RemediationAction,
        parameter: impl Into<String>,
        new_value: f64,
        rationale: impl Into<String>,
    ) -> Self {
        Self {
            action,
            parameter: Some(parameter.into()),
            value: Some(new_value),
            rationale: rationale.into(),
        }
    }
}
