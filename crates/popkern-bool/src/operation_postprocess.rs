//! Post-processing helpers for the boolean pipeline: validation
//! logging, redundant-edge removal, and
//! sliver/watertightness diagnostics.
//!
//! Split out of `operation.rs` to keep the parent under the
//! 500-line structural cap.

use popkern_core::{tolerance::Tolerance, topology::BRep};

use crate::complex_shadow::result_repaired;
use crate::error::BoolOperation;

/// Log any validation issues on a boolean result BRep.
///
/// Runs `validate_all()` and prints a summary to stderr. Does not fail the
/// operation — this is purely diagnostic to surface topological problems early.
/// Catches panics from validation on corrupted topology.
///
/// Only under the `boolean` trace topic (`POPKERN_TRACE=boolean`):
/// `validate_all()` includes the O(n²) surface-surface self-intersection
/// sweep, and running it on every boolean purely to print stderr is
/// overhead no caller can act on. PK-272 took it out of release builds.
/// Debug-assertion builds (the test profile) kept it until 2026-10-14,
/// when the six-axis arm build measured 432 s and 16.5 GB resident with
/// it against 40 s and 0.86 GB without: the sweep runs on rayon's
/// long-lived workers, and each kept ~1 GB. Test harnesses capture
/// stderr, so nothing read the output. The correctness gate for boolean
/// results is `validate::post_check` in `operation.rs`, which runs
/// unconditionally either way. On the main pipeline this is called
/// after `run_output_postprocess` (so it describes the served result,
/// not a transient pre-reconcile state); the no-intersection paths
/// serve their result directly and log it as-is.
pub(crate) fn log_validation_issues(result: &BRep, op: BoolOperation) {
    if !popkern_core::trace::trace_enabled("boolean") {
        return;
    }
    let op_name = match op {
        BoolOperation::Union => "union",
        BoolOperation::Intersection => "intersection",
        BoolOperation::Subtraction => "subtraction",
    };

    // Validation may panic on corrupted topology (invalid SlotMap keys).
    // Catch panics so diagnostics don't crash the pipeline.
    let validation_result =
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| result.validate_all()));

    match validation_result {
        Ok(errors) if !errors.is_empty() => {
            eprintln!(
                "[boolean] validation: {} issues in {} result",
                errors.len(),
                op_name,
            );
            const MAX_LISTED: usize = 8;
            for error in errors.iter().take(MAX_LISTED) {
                eprintln!("[boolean] validation:   {error}");
            }
            if errors.len() > MAX_LISTED {
                eprintln!(
                    "[boolean] validation:   ... {} more suppressed",
                    errors.len() - MAX_LISTED,
                );
            }
        }
        Err(_) => {
            eprintln!(
                "[boolean] validation: panicked on {} result (corrupted topology)",
                op_name,
            );
        }
        _ => {}
    }
}

/// Log post-processing diagnostics: slivers left and watertightness.
///
/// Measures each face for a sliver and watertightness validation on all
/// edges. Results are logged to stderr (diagnostic only, does not fail).
///
/// Debug/the `boolean` trace topic-only (PK-272): before the gate, release
/// builds computed the full sliver and watertightness sweeps and then
/// discarded them — the eprintlns were `#[cfg(debug_assertions)]` but
/// the computation was not. Now nothing is computed unless the output
/// can be observed.
pub(crate) fn log_post_processing_diagnostics(result: &BRep, tolerance: &Tolerance) {
    use crate::imprint::shared_geometry::validate_watertightness;

    if !(cfg!(debug_assertions) || popkern_core::trace::trace_enabled("boolean")) {
        return;
    }

    let sliver_count = crate::slivers::find_slivers(result, tolerance).len();
    if sliver_count > 0 {
        eprintln!("[boolean] post-processing: {sliver_count} sliver(s) stand");
    }

    // Watertightness validation
    let wt_report = validate_watertightness(result, tolerance.linear() * 10.0, 3);
    if !wt_report.is_watertight() {
        eprintln!(
            "[boolean] post-processing: {} watertightness gap(s), max deviation: {:.2e}",
            wt_report.gaps.len(),
            wt_report.max_gap()
        );
    }
}

pub(crate) use crate::operation_postprocess_trace::trace_face_census;

/// Output post-processing pipeline shared by every boolean opcode:
/// stranded-loop pruning, redundant-edge removal, sliver removal,
/// face simplification, micro-edge collapse, and tolerance
/// propagation — each stage census-traced under the boolean trace topic
/// (sliver removal silently deleted a cylinder wall once, PK-150).
#[path = "operation_postprocess_redundant.rs"]
mod redundant;
use redundant::remove_redundant_edges_safe;

pub(crate) fn run_output_postprocess(
    result: &mut BRep,
    tolerance: &Tolerance,
    mut gate: super::postprocess_gate::ValidityGate,
    mut region: crate::serve_region::ServeRegion,
    carried: &crate::serve_region::Carried,
) {
    // Each pass edits only faces `region` admits (the locality
    // decision, docs/architecture/local-boolean-scope.md "the touched
    // region"); the region is re-derived after a pass that edited.
    trace_face_census("pre-postprocess", result);
    // Post-processing: remove redundant edges if the result topology is valid.
    if gate.valid(result) {
        let edits = remove_redundant_edges_safe(result, tolerance, &region);
        gate.edited(edits);
        refresh(&mut region, edits, result, carried);
    }
    trace_face_census("post-redundant", result);

    // Faces and edges too thin to be told from none, each cured by its kind
    // on a copy that is checked; the rest stand and are reported.
    if gate.valid(result) {
        let slivers = crate::slivers::cure_slivers_in(result, tolerance, &region);
        let edits = slivers.cured.len();
        gate.edited(edits);
        refresh(&mut region, edits, result, carried);
    }
    trace_face_census("post-sliver", result);

    // Post-processing: face simplification (§11.2). Merges adjacent
    // co-surfacial faces via KEF, validating after each merge with
    // rollback on regression. The previous implementation was
    // disabled because of a stale-edge-handle bug; the iterate-and-
    // recompute pattern fixes that.
    if gate.valid(result) {
        let edits = crate::postprocess::face_simplify::apply_face_simplification_in(
            result, tolerance, &region,
        );
        result_repaired("face_simplify", edits);
        gate.edited(edits);
        refresh(&mut region, edits, result, carried);
    }
    trace_face_census("post-simplify", result);
    // Note: fix_zero_thickness_sheets remains disabled — its global
    // face-pair comparison is unrelated to this fix and still risky.
    // fix_zero_thickness_sheets(result, tolerance);

    // Post-processing: dissolve redundant collinear valence-2
    // vertices (flush-weld residue). Segment semantics leak into
    // dress-up selection otherwise — a chord-length filter sees half
    // of a physical corner line (the L-union fillet class). Each
    // dissolution is a transactional kve; pcurves cleared by the pass
    // are re-derived immediately below.
    if gate.valid(result) {
        let dissolved = crate::postprocess::collinear_vertex::dissolve_collinear_valence2_vertices(
            result, tolerance, &region,
        );
        result_repaired("collinear_vertex", dissolved);
        gate.edited(dissolved);
        refresh(&mut region, dissolved, result, carried);
        if dissolved > 0 {
            // PK-274: each dissolution is a transactional kve that
            // cleared the pcurves it touched — refill exactly those.
            let _ = result.recompute_pcurves_where_missing();
            if popkern_core::trace::trace_enabled("boolean") || cfg!(debug_assertions) {
                eprintln!(
                    "[boolean] post-processing: dissolved {dissolved} collinear valence-2 vertex(es)"
                );
            }
        }
    }
    trace_face_census("post-collinear-vertex", result);

    // Pinched-keyhole loop normalization (PK-468): an inner loop that
    // shares a vertex with its face's outer loop is a keyhole the walk
    // left split (the M5 countersunk tip cone carried its seam slit +
    // tip rim as a pinch-touching inner loop; the period-window fold
    // in boundary-first collapsed the slit to a zero-width spur and
    // the face meshed empty — 159 open edges on a validator-clean
    // serve). Splice such loops into the outer cycle at the pinch
    // vertex; transactional per merge.
    if gate.valid(result) {
        let keyhole =
            crate::postprocess::keyhole_loop::merge_pinched_keyhole_loops_in(result, &region);
        result_repaired("keyhole_loop", keyhole.merged);
        gate.edited(keyhole.merged + keyhole.declined);
        refresh(&mut region, keyhole.merged, result, carried);
        if keyhole.merged + keyhole.declined > 0
            && (popkern_core::trace::trace_enabled("boolean") || cfg!(debug_assertions))
        {
            eprintln!(
                "[boolean] post-processing: merged {} pinched keyhole loop(s) ({} declined)",
                keyhole.merged, keyhole.declined
            );
        }
    }
    trace_face_census("post-keyhole", result);

    // Exact rims (PK-417): intersection edges that trace a circle are
    // re-spelled as the analytic Arc they are, with co-parameterised
    // pcurves on both faces, so a bore's or a boss's rims select as
    // `circular()` and keep the analytic path downstream — every
    // operation (PK-419 retired the subtraction-only scope once the
    // spine walker seeded a closed rim at its own station).
    // Whole-body by design: a representation upgrade later operations
    // rely on (a cylinder's NURBS rims select as `circular()` and read
    // their sense 40x faster as arcs), not a normalization of the cut;
    // a screen per edge skips everything but circular NURBS.
    let rims = crate::postprocess::exact_rims::promote_exact_rims(result, tolerance);
    if rims.promoted + rims.declined > 0
        && (cfg!(debug_assertions) || popkern_core::trace::trace_enabled("boolean"))
    {
        eprintln!(
            "[boolean] post-processing: {} circular rim(s) promoted to exact arcs ({} declined)",
            rims.promoted, rims.declined
        );
    }
    trace_face_census("post-exact-rims", result);

    crate::postprocess::leftovers::record_leftovers(result, tolerance, &region);

    // PK-244 serving-boundary orientation-flag reconcile: the flag is
    // derived state (loop winding × surface geometry), and boolean
    // merge authors stamped tool-body faces (bore walls, countersink
    // cones, slot planes) with constant flags that the corpus audit
    // measured dishonest. Runs last, after every pcurve author above.
    let flips = region.reconcile_orientation_flags(result);
    if flips > 0 && popkern_core::trace::trace_enabled("boolean") {
        eprintln!("[boolean] post-processing: reconciled {flips} orientation flag(s)");
    }
    crate::postprocess::repair_closed_edge_sense(result);
}

/// Re-derive `region` after a pass that made `edits` (a split-off loop
/// or a re-wired face joins it).
fn refresh(
    region: &mut crate::serve_region::ServeRegion,
    edits: usize,
    result: &BRep,
    carried: &crate::serve_region::Carried,
) {
    if edits > 0 {
        region.refresh(result, carried);
    }
}
