//! Pipeline orchestrator: connects all 5 stages of the boolean pipeline.
//!
//! The [`execute_boolean`] function drives intersection, split, classify,
//! select, and merge in sequence, handling the no-intersection shortcut
//! and accumulating diagnostics on failure.

#[path = "operation_contact_sides.rs"]
pub(crate) mod contact_sides;
#[path = "operation_helpers.rs"]
pub(crate) mod helpers;
#[path = "operation_pcurve_coherence.rs"]
mod helpers_pcurve_coherence;
#[path = "operation_no_intersection.rs"]
pub(crate) mod no_intersection;
#[path = "operation_relation_probes.rs"]
pub(crate) mod relation_probes;

#[path = "operation_contact.rs"]
pub(crate) mod contact;
#[path = "operation_contact_rim.rs"]
mod contact_rim;
#[path = "operation_containment.rs"]
mod containment;
#[path = "operation_empty.rs"]
mod empty;
#[path = "operation_postprocess.rs"]
mod postprocess;
#[path = "operation_postprocess_gate.rs"]
mod postprocess_gate;
#[path = "operation_serve.rs"]
pub(crate) mod serve;
#[path = "operation_shortcut_oracle.rs"]
mod shortcut_oracle;
#[path = "operation_tangent_pinch.rs"]
pub(crate) mod tangent_pinch;

use postprocess::log_validation_issues;

use popkern_core::{tolerance::Tolerance, topology::BRep};

use crate::cancellation::CancellationToken;
use crate::error::{BoolDiagnostics, BoolError, BoolOperation, PhaseMetric, Stage};
use crate::intersect::find_intersections_with_aabbs;
use crate::progress::{ProgressEvent, ProgressReporter};

const TOTAL_PHASES: usize = 6;

/// Notify the reporter (if any) that a stage just completed.
///
/// Takes `&mut Option<...>` so the caller can re-borrow `progress`
/// across multiple calls without moving it.
fn report_phase(
    reporter: &mut Option<&mut dyn ProgressReporter>,
    stage: Stage,
    phase_index: usize,
    duration: Option<std::time::Duration>,
    entity_count: usize,
) {
    if let Some(r) = reporter.as_deref_mut() {
        r.on_phase(ProgressEvent {
            stage,
            phase_index,
            total_phases: TOTAL_PHASES,
            duration,
            entity_count,
        });
    }
}

/// Check `cancel` and short-circuit with `BoolError::Cancelled` if set.
///
/// `Option<&CancellationToken>` keeps existing call sites that pass
/// `None` zero-cost — there is no atomic load when the caller did not
/// supply a token.
#[inline]
fn check_cancel(cancel: Option<&CancellationToken>) -> Result<(), BoolError> {
    if let Some(t) = cancel
        && t.is_cancelled()
    {
        return Err(BoolError::Cancelled);
    }
    Ok(())
}

use self::no_intersection::handle_no_intersection;

#[path = "operation_sense_rescue.rs"]
mod sense_rescue;
pub(crate) use sense_rescue::{answer_contacts, execute_boolean_full};

/// Execute a boolean operation on two BRep solids.
///
/// Runs the full five-stage pipeline: intersect, split, classify, select,
/// and merge. When no intersection curves are found, takes a shortcut based
/// on the spatial relationship between the two solids.
///
/// # Arguments
///
/// * `op` — the boolean set operation to perform.
/// * `a` — the first (left-hand) operand solid.
/// * `b` — the second (right-hand) operand solid.
/// * `tolerance` — geometric tolerance for all distance and coincidence tests.
///
/// # Errors
///
/// Returns [`BoolError`] describing the failure, wrapping partial diagnostics
/// from whichever stage failed.
pub(crate) fn execute_boolean(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
) -> Result<BRep, BoolError> {
    execute_boolean_with_policy(
        op,
        a,
        b,
        tolerance,
        crate::options::NonManifoldPolicy::Decline,
    )
}

/// [`execute_boolean`] under an explicit non-manifold policy.
pub(crate) fn execute_boolean_with_policy(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    policy: crate::options::NonManifoldPolicy,
) -> Result<BRep, BoolError> {
    execute_boolean_with_boxes(op, a, b, tolerance, policy, None)
}

/// [`execute_boolean_with_policy`] given each operand's face boxes
/// (`compute_face_aabbs`), already built by the caller for its own
/// tests, so the intersection stage does not build them again.
pub(crate) fn execute_boolean_with_boxes(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    policy: crate::options::NonManifoldPolicy,
    boxes: Option<OperandBoxes<'_>>,
) -> Result<BRep, BoolError> {
    execute_boolean_full(
        op,
        a,
        b,
        tolerance,
        &mut Vec::new(),
        None,
        None,
        policy,
        boxes,
    )
}

/// [`execute_boolean_with_boxes`] with construction's touches beside
/// the body, `held` the operands' own (`execute_boolean_touches`).
pub(crate) fn execute_boolean_with_touches(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    policy: crate::options::NonManifoldPolicy,
    boxes: Option<OperandBoxes<'_>>,
    held: &[popkern_core::geometry::Point3],
) -> Result<(BRep, crate::contact_curves::Touches), BoolError> {
    sense_rescue::execute_boolean_touches(
        op,
        a,
        b,
        tolerance,
        &mut Vec::new(),
        None,
        None,
        policy,
        boxes,
        held,
    )
}

/// Each operand's face boxes, as `compute_face_aabbs` builds them.
pub(crate) type OperandBoxes<'a> = [&'a [(
    popkern_core::topology::FaceHandle,
    popkern_core::geometry::intersection::surface_subdivision::Aabb,
)]; 2];

/// Execute a boolean and populate `metrics` with per-stage timing samples.
///
/// Backwards-compatible wrapper used by `boolean_with_diagnostics`.
pub(crate) fn execute_boolean_with_metrics(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
) -> Result<BRep, BoolError> {
    execute_boolean_observed(op, a, b, tolerance, metrics, None, None)
}

/// [`execute_boolean`] observed: per-stage `metrics`, polled for
/// `cancel` and reported to `progress` (the public cancellable and
/// progress entry points).
pub(crate) fn execute_boolean_observed(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
    cancel: Option<&CancellationToken>,
    progress: Option<&mut dyn ProgressReporter>,
) -> Result<BRep, BoolError> {
    execute_boolean_full(
        op,
        a,
        b,
        tolerance,
        metrics,
        cancel,
        progress,
        crate::options::NonManifoldPolicy::Decline,
        None,
    )
}

/// The staged boolean pipeline body (intersect → split → classify →
/// select → merge → validate). Runs the operands exactly as given,
/// borrowed: only the no-intersection shortcut, which combines them,
/// takes copies (PK-815: the late cut of a 255-face disc copied it twice
/// per boolean); the mixed-sense rescue orchestration lives in
/// [`sense_rescue::execute_boolean_full`].
#[allow(clippy::too_many_arguments)]
pub(super) fn execute_boolean_pipeline(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
    cancel: Option<&CancellationToken>,
    mut progress: Option<&mut dyn ProgressReporter>,
    policy: crate::options::NonManifoldPolicy,
    boxes: Option<OperandBoxes<'_>>,
) -> Result<(BRep, crate::contact_curves::Touches), BoolError> {
    check_cancel(cancel)?;
    if popkern_core::trace::trace_enabled("boolean") {
        eprintln!(
            "  [exec] execute_boolean {op:?} ({} vs {} faces)",
            a.faces.len(),
            b.faces.len()
        );
    }

    // Stage 1: Intersect — compute face-face intersection curves.
    let t_intersect = popkern_core::time::Stopwatch::start();
    let mut intersection_result =
        find_intersections_with_aabbs(a, b, boxes.map(|x| x[0]), boxes.map(|x| x[1]), tolerance)
            .map_err(|diag| diag.into_error())?;
    let elapsed_intersect = t_intersect.elapsed();
    let count_intersect = intersection_result.records.len();
    metrics.push(PhaseMetric {
        stage: Stage::Intersection,
        duration: elapsed_intersect,
        entity_count: count_intersect,
    });
    report_phase(
        &mut progress,
        Stage::Intersection,
        0,
        elapsed_intersect,
        count_intersect,
    );
    check_cancel(cancel)?;
    let pinches = tangent_pinch::pinches(op, (a, b), &intersection_result.crossings, tolerance);

    // No-intersection shortcut.
    if popkern_core::trace::trace_enabled("boolean") {
        helpers::trace_records(
            &intersection_result.records,
            intersection_result.coincidence.face_overlaps.len(),
        );
    }
    // Records along which the faces are tangent are where the operands
    // touch, not where one crosses into the other: material keeps its
    // side across them, so they bound no region and leave the
    // arrangement, going to the contact reading as curves (W3c), every
    // one of them, beside crossing records too (a rod lying along a
    // stepped block's lower top and running into the step: the line
    // in the arrangement was merged away and the union served touching
    // itself along it).
    let (tangent, crossing): (Vec<_>, Vec<_>) = std::mem::take(&mut intersection_result.records)
        .into_iter()
        .partition(|r| crate::contact_curves::is_contact_curve(r, (a, b), tolerance));
    let (tangent, crossing) =
        crate::contact_curves::beside_crossings(tangent, crossing, (a, b), tolerance);
    intersection_result.records = crossing;
    intersection_result
        .contact_curves
        .extend(tangent.iter().map(crate::contact_curves::as_contact_curve));
    // A residue alone is one operand's face crossing the other's surface
    // outside its trim: with nothing else met and nothing coincident the
    // boundaries cross nowhere, and the bodies' relation is their
    // touches' to say. Taken as an intersection, two millimetre cones
    // touching from outside beside their rims went to the arrangement,
    // which dropped both residues and read one cone inside the other by
    // rays (the union served it alone; generated corpus CF-E 6695,
    // PK-1397).
    let residues_only = intersection_result.coincidence.is_empty()
        && intersection_result
            .records
            .iter()
            .all(|r| r.residue_owner_a.is_some());
    if residues_only {
        intersection_result.records.clear();
    }
    // Coincident-body containment shortcut — verified geometrically
    // (see `operation_containment.rs`), with or without records: two
    // identical cones a thousandth the size met in no record, and the
    // no-records path read every probe of their coincident boundaries
    // On and declined.
    if let Some(contained) =
        containment::coincident_containment(op, a, b, &intersection_result, tolerance)
    {
        crate::complex_shadow::subsumed_pass_fired("containment_shortcut", 1, 0.0);
        let (x, y) = (a.clone(), b.clone());
        let result = match contained {
            containment::Contained::AInB => {
                no_intersection::handle_containment(op, x, y, tolerance)
            }
            containment::Contained::BInA => {
                no_intersection::handle_reverse_containment(op, x, y, tolerance)
            }
        };
        if shortcut_oracle::oracle_enabled() {
            let ix = &intersection_result;
            shortcut_oracle::compare("containment", op, (a, b), ix, tolerance, policy, &result);
        }
        return result.map(|body| (body, Default::default()));
    }

    if intersection_result.records.is_empty() {
        if popkern_core::trace::trace_enabled("boolean") {
            eprintln!("  [exec] -> no-records containment path");
        }
        let touches = crate::contact_curves::Touches {
            points: crate::tolerance_zone::contact_candidates::touches_without_records(
                (a, b),
                &intersection_result,
                tolerance.linear(),
            ),
            curves: intersection_result.contact_curves.clone(),
            contacts: Vec::new(),
            pinches,
        };
        let result = handle_no_intersection(
            op,
            a.clone(),
            b.clone(),
            &intersection_result.aabbs_a,
            &intersection_result.aabbs_b,
            &intersection_result.contacts,
            tolerance,
        );
        return result.map(|body| (body, touches));
    }

    // §6.4: deferred ON audit. When the coincidence map contains
    // partial-overlap pairs, log the count so callers (and debug
    // builds) know how many ambiguous-on cases exist. The audit
    // itself is read-only and runs after assembly via the
    // public `classify_on_deferred::audit_ambiguous_on_classifications`
    // helper for callers that want to inspect or override the
    // immediate ON resolution.
    #[cfg(debug_assertions)]
    {
        let ambiguous =
            crate::classify_on_deferred::find_ambiguous_pairs(&intersection_result.coincidence);
        if !ambiguous.is_empty() {
            eprintln!(
                "[boolean] {} ambiguous-on face pair(s) detected (partial overlaps)",
                ambiguous.len()
            );
        }
    }

    // Bodies that only touch (opposite contact faces, point records).
    if let Some(result) = contact::touching_only(op, a, b, &intersection_result, tolerance) {
        crate::complex_shadow::subsumed_pass_fired("touching_shortcut", 1, 0.0);
        let result = Ok(result);
        if shortcut_oracle::oracle_enabled() {
            let ix = &intersection_result;
            shortcut_oracle::compare("touching", op, (a, b), ix, tolerance, policy, &result);
        }
        return result.map(|body| (body, Default::default()));
    }

    // The cellular stage serves from the operands and the
    // intersection. A face-level split, classification and selection
    // used to run first, and fed nothing but an empty-selection
    // containment shortcut the cellular stage answers by itself: with
    // them skipped the workspace suite (10101 tests) passed unchanged,
    // and a 64-slot disc's late cut took 8.0 ms instead of 10.2 (the
    // first 3.9 instead of 5.0; PK-814).
    let mut touches = crate::contact_curves::Touches {
        pinches,
        ..Default::default()
    };
    serve::select_and_serve(
        a,
        b,
        &intersection_result,
        op,
        tolerance,
        metrics,
        &mut progress,
        policy,
        &mut touches,
    )
    .map(|body| (body, touches))
}

impl BoolDiagnostics {
    /// Extract the error from diagnostics, or produce a generic error if none.
    pub(crate) fn into_error(self) -> BoolError {
        self.error.unwrap_or_else(|| BoolError::MergeFailed {
            stage: format!("{:?}", self.failed_stage),
            reason: "unknown error in boolean pipeline".to_string(),
        })
    }
}

/// First face with surface geometry whose loop half-edges are missing
/// a pcurve — the cellular acceptance gate's completeness scan
/// (PK-463). `None` = trim inventory complete.
pub(crate) fn first_missing_pcurve_face(r: &BRep) -> Option<popkern_core::topology::FaceHandle> {
    for (fh, fd) in &r.faces {
        if fd.surface.is_none() {
            continue;
        }
        for lh in std::iter::once(fd.outer_loop).chain(fd.inner_loops.iter().copied()) {
            let Some(ld) = r.loops.get(lh) else { continue };
            let start = ld.half_edge;
            let mut he = start;
            for _ in 0..r.half_edges.len() + 1 {
                let Some(h) = r.half_edges.get(he) else { break };
                if h.pcurve.is_none() {
                    return Some(fh);
                }
                he = h.next;
                if he == start {
                    break;
                }
            }
        }
    }
    None
}

#[cfg(test)]
#[path = "operation_tests.rs"]
mod tests;
