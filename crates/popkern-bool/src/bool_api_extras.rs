//! Extra public boolean entry points: remediation-aware and
//! provenance-tracking variants.
//!
//! Split out of `lib.rs` to keep the parent under the 500-line cap.

use popkern_core::topology::BRep;
use popkern_core::topology::entity_history::EntityHistory;

use crate::error::{BoolDiagnostics, BoolError, BoolOperation};
use crate::{boolean_ref, operation, validate};

/// Perform a boolean and, on failure, return the error together with
/// a context-aware [`crate::error::Remediation`] hint (§13.4).
///
/// This wraps the boolean pipeline. No perturbation retry runs (plan
/// Stage 7d retired it), so the hint carries
/// `perturbation_attempted: false` and may recommend
/// [`crate::perturbation::boolean_with_perturbation`] as an explicit
/// next step, or the next-best action (typically a tolerance bump).
///
/// The hint also includes a concrete suggested tolerance `value`
/// computed from the caller-supplied `tol`, so UIs can display the
/// "try `linear = 1e-5`" suggestion without computing it themselves.
///
/// On success, the hint is `None` and the caller gets the result
/// solid plus the full diagnostics bundle (phase metrics, warnings
/// from post-check, etc.).
pub fn boolean_with_remediation(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
) -> Result<(BRep, BoolDiagnostics), crate::error::RemediatedError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        // The straight-through pipeline: no perturbation retry (plan
        // Stage 7d), so the hint may recommend `boolean_with_perturbation`.
        let perturbation_attempted = false;
        let result = operation::execute_boolean(op, a, b, &tol);

        match result {
            Ok(brep) => Ok((brep, BoolDiagnostics::default())),
            Err(err) => {
                let ctx = crate::error::RemediationContext {
                    tolerance: Some(&tol),
                    perturbation_attempted,
                    gap: crate::gap_to_close(&err, &[a, b]).map(|near| near.gap),
                };
                let hint = err.remediation_hint_with_context(&ctx);
                Err(crate::error::RemediatedError { error: err, hint })
            }
        }
    })
}

/// Perform a boolean operation and enforce post-validation on the result.
///
/// Runs the standard boolean pipeline, then applies the post-check
/// validator (manifold edges, Euler-Poincaré, half-edge cycles, watertightness,
/// face orientation, and optional self-intersection). Any `Severity::Error`
/// or `Severity::Critical` finding causes the operation to return
/// [`BoolError::ValidationFailed`] with a concatenated description.
///
/// This is the strict counterpart to [`crate::boolean`]: prefer it when the
/// caller needs a guaranteed-valid result and is willing to fail on degenerate
/// boolean cases that the lenient pipeline would tolerate.
///
/// # Arguments
///
/// * `op` — the boolean set operation.
/// * `a`, `b` — operand solids (cloned).
/// * `tol` — geometric tolerance.
/// * `check_self_intersection` — opt in to the O(n²) result self-intersection
///   check (§9.2). Off by default in the lenient path; recommended for any
///   strict workflow.
pub fn boolean_strict(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    check_self_intersection: bool,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        use crate::error::Severity;

        let result = boolean_ref(op, a, b)?;
        let report = validate::post_check::post_check(&result, &tol, check_self_intersection);

        let errors: Vec<String> = report
            .findings
            .iter()
            .filter(|f| matches!(f.severity, Severity::Error | Severity::Critical))
            .map(|f| f.message.clone())
            .collect();

        if errors.is_empty() {
            Ok(result)
        } else {
            Err(BoolError::ValidationFailed(errors.join("; ")))
        }
    })
}

/// Perform a boolean and return both the result and where each of its
/// entities came from ([`BRep::history_of`]).
pub fn boolean_with_provenance(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
) -> Result<(BRep, EntityHistory), BoolError> {
    popkern_core::kept_report!({
        let result = boolean_ref(op, a, b)?;
        let history = result.history_of(&[a, b]);
        Ok((result, history))
    })
}
