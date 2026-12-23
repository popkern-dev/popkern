//! Stage 5 and the served-body tail of the boolean pipeline (split
//! from `operation.rs` under the file-size ratchet): the selection
//! (`operation_select.rs`), pcurve recompute,
//! post-validation and post-processing — and the CLOSURE postcondition
//! on the served body (PK-555).
//!
//! Closure: when both operands are closed (no free half-edge, i.e. no
//! half-edge that is its own twin), the served body must be closed
//! too. A free half-edge that survives post-processing is an open
//! seam in the mesh (measured: the angled tapped hole's entry-chamfer
//! cut once kept 5 free half-edges — 215 open mesh edges and a split
//! chamfer cone). A body failing closure declines the boolean.

use popkern_core::{tolerance::Tolerance, topology::BRep};

use crate::error::{BoolError, BoolOperation, PhaseMetric, Stage};
use crate::intersect::IntersectionResult;
use crate::progress::ProgressReporter;

use super::postprocess::{
    log_post_processing_diagnostics, log_validation_issues, run_output_postprocess,
};

#[path = "operation_select.rs"]
mod select;
use select::Selected;

/// Half-edges that are their own twin (free boundary half-edges).
pub(super) fn free_half_edges(brep: &BRep) -> usize {
    brep.half_edges
        .iter()
        .filter(|(handle, he)| he.mate() == Some(*handle))
        .count()
}

/// One boolean's selection and serve: its operands, their intersection,
/// and what the caller hears.
struct Stage5<'a, 'p> {
    a: &'a BRep,
    b: &'a BRep,
    ix: &'a IntersectionResult,
    op: BoolOperation,
    tolerance: &'a Tolerance,
    policy: crate::options::NonManifoldPolicy,
    metrics: &'a mut Vec<PhaseMetric>,
    progress: &'a mut Option<&'p mut dyn ProgressReporter>,
    touches: &'a mut crate::contact_curves::Touches,
    started: popkern_core::time::Stopwatch,
}

/// Select fragments (`operation_select.rs`: the extent and selection
/// ladders) and serve the result through the post-merge tail and the
/// closure postcondition (see the module docs).
#[allow(clippy::too_many_arguments)]
pub(super) fn select_and_serve(
    original_a: &BRep,
    original_b: &BRep,
    intersection_result: &IntersectionResult,
    op: BoolOperation,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
    progress: &mut Option<&mut dyn ProgressReporter>,
    policy: crate::options::NonManifoldPolicy,
    touches: &mut crate::contact_curves::Touches,
) -> Result<BRep, BoolError> {
    let mut stage = Stage5 {
        a: original_a,
        b: original_b,
        ix: intersection_result,
        op,
        tolerance,
        policy,
        metrics,
        progress,
        touches,
        started: popkern_core::time::Stopwatch::start(),
    };
    let (body, carried) = match stage.select()? {
        Selected::Split(body) => return Ok(*body),
        Selected::Merged(merged) => *merged,
    };
    let served = stage.serve(body, &carried)?;
    let open = free_half_edges(&served);
    let closed_operands = free_half_edges(original_a) == 0 && free_half_edges(original_b) == 0;
    if !closed_operands || open == 0 {
        return Ok(served);
    }
    Err(unclosed(open))
}

/// An assembled body as it may serve: valid, with a pcurve on every face
/// use. The assembly leaves record-use pcurves to the recompute, whose
/// skips (a projection failure) are silent: a body missing one meshed
/// torn on the chamfered rod (PK-463).
pub(crate) fn complete(mut body: BRep) -> Result<BRep, BoolError> {
    if let Err(e) = body.validate() {
        super::helpers_pcurve_coherence::trace_cellular_nonmanifold(&body);
        return Err(BoolError::ValidationFailed(format!(
            "assembled result invalid: {e}"
        )));
    }
    let _ = body.recompute_pcurves_where_missing();
    match super::first_missing_pcurve_face(&body) {
        None => Ok(body),
        Some(face) => Err(BoolError::ValidationFailed(format!(
            "face {face:?} pcurve-incomplete after recompute"
        ))),
    }
}

fn unclosed(open: usize) -> BoolError {
    BoolError::ValidationFailed(format!(
        "result of two closed operands carries {open} free half-edge(s) after \
         post-processing — declining rather than serving an open body"
    ))
}

impl Stage5<'_, '_> {
    /// The post-merge tail on a selected body (it arrives validated in
    /// full): pcurve recompute, post-validation, post-processing and stub
    /// repair.
    fn serve(
        &mut self,
        result: BRep,
        carried: &crate::serve_region::Carried,
    ) -> Result<BRep, BoolError> {
        // The touches the vertex table resolved on no record go to the
        // contact reading with the body (`answer_contacts`, W3b).
        self.touches.points.clone_from(&carried.contacts);
        self.touches.curves.clone_from(&self.ix.contact_curves);
        let (elapsed, count) = (self.started.elapsed(), result.faces.len());
        self.metrics.push(PhaseMetric {
            stage: Stage::Merge,
            duration: elapsed,
            entity_count: count,
        });
        super::report_phase(self.progress, Stage::Merge, 4, elapsed, count);
        finish(
            result,
            (carried, true),
            self.tolerance,
            &|| super::empty::certify_empty_result(self.op, self.a, self.b),
            Some(self.op),
            self.metrics,
            self.progress,
        )
    }
}

/// The served body's acceptance and output repairs, shared by every
/// assembled result: pcurve completion, the pre-check retirements, the
/// post-check with its reconciliation retry, output post-processing,
/// the coherence and tolerance gates. `certify_empty` decides whether
/// an emptied result is the answer; `op` labels the diagnostics of a
/// two-operand boolean.
#[allow(clippy::too_many_arguments)]
pub(crate) fn finish(
    result: BRep,
    (carried, validated): (&crate::serve_region::Carried, bool),
    tolerance: &Tolerance,
    certify_empty: &dyn Fn() -> Result<(), BoolError>,
    op: Option<BoolOperation>,
    metrics: &mut Vec<PhaseMetric>,
    progress: &mut Option<&mut dyn ProgressReporter>,
) -> Result<BRep, BoolError> {
    // Recompute pcurves so that the tessellation pipeline can build
    // accurate trim loops. Boolean merge may leave seam edges and
    // original-operand edges without pcurves — only faces with a gap
    // in their pcurve inventory are recomputed (PK-274): a face the
    // merge carried over intact keeps its authoritative pcurves.
    // Pcurve edits keep a validity verdict: `validate()` reads none.
    let mut gate = if validated {
        super::postprocess_gate::ValidityGate::known(true)
    } else {
        super::postprocess_gate::ValidityGate::new()
    };
    let mut result = result;
    if let Err(e) = result.recompute_pcurves_where_missing()
        && popkern_core::trace::trace_enabled("boolean")
    {
        eprintln!("[boolean] pcurve recompute declined: {e}");
    }
    super::helpers_pcurve_coherence::normalize_output_loop_charts(&mut result);

    let region = crate::serve_region::ServeRegion::of(&result, carried);
    gate.edited(super::helpers::pre_check_retire_and_empty_gate(
        &mut result,
        certify_empty,
        tolerance,
        &region,
    )?);
    // A certified empty result (the gate above declines the rest) is
    // served as a bare `BRep::new`, like every other empty path — not
    // as the builder's solid and shell with nothing in them (a
    // line-contact intersection served one shell of zero faces,
    // PK-966).
    if result.faces.is_empty() {
        return Ok(BRep::new());
    }

    // §12.5 / §7.3: gated post-validation. Run the boolean-specific
    // post-check (manifold, Euler, half-edge cycles, watertightness).
    // Surface any errors as a structured failure rather than silently
    // returning a corrupted result. The merge-phase cut-behavior fix
    // (commit history) made this consistently green; if a future
    // change regresses, fail loudly.
    let t_validate = popkern_core::time::Stopwatch::start();
    // Check 9 skips only the carried edges still equal to their sources
    // (the journal reads every write since the assembly; PK-1394).
    let unchanged = carried.unchanged(&result);
    let pc_errors: Vec<String> = super::helpers::validate_with_junction_reconcile_retry(
        &mut result,
        tolerance,
        &unchanged,
        &mut gate,
    );
    let elapsed_validate = t_validate.elapsed();
    let count_validate = result.faces.len();
    metrics.push(PhaseMetric {
        stage: Stage::Validation,
        duration: elapsed_validate,
        entity_count: count_validate,
    });
    super::report_phase(
        progress,
        Stage::Validation,
        5,
        elapsed_validate,
        count_validate,
    );
    if !pc_errors.is_empty() {
        super::helpers::trace_invalid_result(&result);
        return Err(BoolError::ValidationFailed(pc_errors.join("; ")));
    }
    run_output_postprocess(&mut result, tolerance, gate, region, carried);
    super::postprocess::decline_on_unrepairable_stubs(&mut result, tolerance)?;
    crate::postprocess::curveless_edge::repair_or_decline_curveless_edges(&mut result, tolerance)?;

    // Pcurve COHERENCE sweep for doubly-periodic (torus) faces —
    // mechanics and rationale in `operation_pcurve_coherence.rs`.
    super::helpers_pcurve_coherence::recompute_incoherent_periodic_pcurves(&mut result);
    // A cavity wired as a solid of its own (assembly nests shells before
    // the trims are final) joins the solid holding it, now decidable.
    let nested = crate::postprocess::cavity_nesting::nest_inverted_solid_shells(&mut result)?;
    if nested > 0 && popkern_core::trace::trace_enabled("boolean") {
        eprintln!("[boolean] post-processing: {nested} inverted shell(s) nested as cavities");
    }
    // The served body's faces must bound regions of their charts
    // (PK-836, PK-862): coincident cooriented cylinder faces once served
    // with loops winding round the period (validate() passes them, the
    // body measured 16587 mm^3 of nothing). Checked here, after the
    // output repairs re-register pcurves; a face that still winds gets
    // its pcurves re-derived once, else the boolean declines.
    super::helpers_pcurve_coherence::gate_loop_period_winding(&mut result)
        .map_err(BoolError::ValidationFailed)?;

    crate::serve_tolerances::settle_served(&mut result, carried)?;

    // The output repairs can remove the last faces (a zero-height
    // sliver ring is all a line contact keeps): the same certificate
    // decides whether that emptiness is the answer.
    if result.faces.is_empty() {
        certify_empty()?;
        return Ok(BRep::new());
    }

    // Debug/the boolean trace topic diagnostics on the SERVED result. This runs
    // after run_output_postprocess deliberately (PK-272): the earlier
    // placement fired before reconcile_orientation_flags and reported
    // transient winding findings that the served result doesn't have.
    if let Some(op) = op {
        log_validation_issues(&result, op);
    }

    // Post-processing diagnostics: sliver detection and watertightness.
    log_post_processing_diagnostics(&result, tolerance);

    Ok(result)
}
