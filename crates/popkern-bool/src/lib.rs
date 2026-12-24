#![warn(missing_docs)]
#![allow(clippy::result_large_err)]

//! popkern-bool: Boolean set operations on BRep solids.
//!
//! Provides union, intersection, and subtraction operations on
//! [`BRep`](popkern_core::topology::BRep) solid models.
//!
//! # Pipeline
//!
//! Each boolean operation proceeds through five stages:
//!
//! 1. **Intersect** — compute face-face intersection curves.
//! 2. **Split** — trim faces along those curves.
//! 3. **Classify** — label each fragment as inside, outside, or on-boundary.
//! 4. **Select** — choose which fragments belong to the result.
//! 5. **Merge** — stitch fragments into a valid closed solid.
//!
//! # Example
//!
//! ```rust,ignore
//! use popkern_bool::{BoolOperation, boolean};
//!
//! let result = boolean(BoolOperation::Union, solid_a, solid_b, None)?;
//! ```

pub mod adaptive_precision;
mod bool_api_core;
mod bool_api_extras;
mod bool_api_ref;
pub mod cancellation;
pub mod cellular;
pub mod chart_walk_fallback;
pub(crate) mod classify;
pub(crate) mod classify_uv_loops;
pub(crate) mod clip;
mod clip_boundary_edges;
mod clip_endpoint_far;
mod clip_endpoint_refine;
mod clip_far_junction;
mod clip_reauthor;
mod clip_retrim_on_source;
mod clip_triple_junction;
mod closed_source_window;
pub mod coincidence;
/// The merged cell complex (PK-964).
pub(crate) mod complex;
pub mod complex_shadow;
mod contact_curves;
mod contact_undecided;
pub mod csg;
mod curve_projection;
pub mod decision;
mod diagnostics_contacts;
mod entity_lineage;
mod entity_lineage_carry;
mod entity_naming;
mod entity_naming_edges;
mod entity_naming_index;
mod entity_naming_result;
mod entity_naming_topo;
mod entity_sources;
pub mod error;
mod error_remediation;
mod face_box;
mod face_box_analytic;
mod face_region_probe;
mod general;
pub mod history;
pub(crate) mod history_check;
pub mod imprint;
pub mod instancing;
pub(crate) mod intersect;
pub(crate) mod intersect_band_lattice;
pub(crate) mod intersect_edge_face;
pub(crate) mod intersect_edge_face_coincident;
pub(crate) mod intersect_edge_face_shared_ends;
pub(crate) mod intersect_edge_face_window;
pub(crate) mod intersect_edge_face_zone;
pub(crate) mod intersect_edge_in_face;
pub(crate) mod intersect_edge_in_face_spans;
pub(crate) mod intersect_residue_filter;
pub(crate) mod intersect_residue_split;
pub(crate) mod intersect_residue_witness;
mod kind_gate;
pub(crate) mod merge;
mod pcurve_box;
pub(crate) mod periodic_chart_parity;
pub(crate) mod periodic_chart_parity_torus;
pub mod pieces;
mod split_serve;
pub mod sub_tolerance;
mod wire_boolean;
pub use history_check::check as check_history;
pub use kind_gate::require_operand as require_operand_kind;
pub use wire_boolean::boolean_with_wire;
pub mod propagation_report;
mod record_coparam;
pub(crate) mod record_side_witness;
pub(crate) mod scope;
pub(crate) mod serve_region;
pub(crate) mod serve_tolerances;

pub mod multi_body;
pub(crate) mod operation;
mod operation_postprocess_trace;
pub mod ops;
pub mod options;
pub mod parallel;
pub mod partition;
pub mod perturbation;
pub mod postprocess;
pub mod progress;
pub mod sheet;
pub(crate) mod split;
pub(crate) mod split_inner_loop;
pub mod tangent_analysis;
pub mod tolerance;
pub(crate) mod tolerance_zone;
pub mod validate;

pub use bool_api_core::boolean_bodies;
pub use bool_api_extras::{boolean_strict, boolean_with_provenance, boolean_with_remediation};
pub use bool_api_ref::{boolean_ref, intersection_ref, subtraction_ref, union_ref};
pub use classify::{point_in_solid, point_in_solid_final};
pub use csg::{CsgNode, csg_eval};
pub use ops::contact::{
    BodyContact, TouchExtent, contact_report, symmetric_difference, symmetric_difference_bodies,
};
pub use options::{BoolOptions, NonManifoldPolicy};
pub use partition::{
    BodySet, FALLBACK_COUNTING_LIMIT, Interface, MAX_BODIES, Partition, RegionInfo, RegionSolid,
    RegionSolids, SetExpr, SplitPiece, SplitResult, nary_boolean, nary_boolean_bodies,
    nary_boolean_where, nary_boolean_where_bodies, partition, split,
};

pub use diagnostics_contacts::OperandContact;
pub use error::{
    BoolDiagnostics, BoolError, BoolOperation, Classification, ContactKind, NonManifoldContact,
    PointClassification, Stage,
};
pub use ops::imprint::FaceClass;
pub use ops::interference::{InterferenceMode, InterferenceReport, interference_check};
pub use postprocess::quality::{QualityReport, QualityThresholds, quality_report};
pub use postprocess::sliver_removal::{SliverRemovalReport, remove_slivers};
pub use progress::{CaptureReporter, NullReporter, ProgressEvent, ProgressReporter};
pub use sheet::{
    SheetBooleanResult, SheetOperationKind, SideOfSheet, boolean_with_sheets,
    classify_sheet_operation, is_closed_solid, is_sheet_body, side_of_sheet,
};

#[cfg(test)]
mod error_and_tracking_tests;
#[cfg(test)]
mod error_remediation_tests;
#[cfg(test)]
mod integration_tests;
#[cfg(test)]
mod integration_tests_curved;
#[cfg(test)]
mod integration_tests_curved_regression;
#[cfg(test)]
mod integration_tests_hole_debug;
#[cfg(test)]
mod integration_tests_multicurve;
#[cfg(test)]
mod translate_helper_tests;

use popkern_core::history::TrackingContext;
use popkern_core::{tolerance::Tolerance, topology::BRep};

/// Perform a boolean operation on two solids, consuming both inputs.
///
/// Returns the result solid on success, or a [`BoolError`] describing the failure.
///
/// # Arguments
///
/// * `op` — the boolean set operation to perform.
/// * `a` — the first (left-hand) operand solid.
/// * `b` — the second (right-hand) operand solid.
/// * `tol` — geometric tolerance for all distance and coincidence tests.
pub fn boolean(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        bool_api_core::boolean_under(op, a, b, tol, tracking, options::NonManifoldPolicy::Decline)
            .map(|pieces| pieces.body)
    })
}

/// [`boolean`] with [`BoolOptions`]: today, how a result that would be
/// non-manifold is handled ([`NonManifoldPolicy`]). With the default
/// options it is exactly [`boolean`].
///
/// ```
/// use popkern_bool::{
///     BoolOperation, BoolOptions, NonManifoldPolicy, boolean_bodies, boolean_with_options,
/// };
/// use popkern_core::{geometry::Transform3, topology::BRep};
///
/// let a = BRep::unit_cube().unwrap();
/// // A second cube touching the first along one edge only.
/// let b = BRep::unit_cube()
///     .unwrap()
///     .transform(&Transform3::translation(1.0, 1.0, 0.0))
///     .unwrap();
/// let general = BoolOptions { non_manifold: NonManifoldPolicy::General };
/// let body =
///     boolean_with_options(BoolOperation::Union, a.clone(), b.clone(), None, &general)
///         .unwrap();
/// assert!(!body.contacts().is_empty());
/// assert!(body.validate_all().is_empty());
/// // Split, the two cubes are two bodies.
/// let split = BoolOptions { non_manifold: NonManifoldPolicy::SplitToManifold };
/// let bodies = boolean_bodies(BoolOperation::Union, a, b, None, &split).unwrap();
/// assert_eq!(bodies.len(), 2);
/// ```
///
/// # Errors
///
/// As [`boolean`]; under [`NonManifoldPolicy::General`] a non-manifold
/// result serves as one general body ([`BoolError::GeneralBodyDeclined`]
/// when its pieces cannot be glued valid); under
/// [`NonManifoldPolicy::SplitToManifold`] pieces that touch are several
/// bodies, [`BoolError::SplitIntoBodies`] here ([`boolean_bodies`]
/// returns them); pieces that cannot be served valid decline with
/// [`BoolError::NonManifoldResult`].
pub fn boolean_with_options(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    tracking: Option<&mut TrackingContext>,
    options: &BoolOptions,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        bool_api_core::boolean_one(op, a, b, tol, tracking, options)
    })
}

/// Concatenate two solids into ONE multi-solid [`BRep`] with NO
/// boolean semantics: every shell of `b` is copied beside `a`'s.
/// This is the whole-document view (an export or render of several
/// bodies at once) — no classification runs, so kissing or even
/// overlapping bodies concatenate verbatim. For material semantics
/// use [`boolean`].
///
/// # Errors
///
/// Returns [`BoolError`] if the structural copy fails.
pub fn concatenate_solids(a: BRep, b: BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ operation::helpers::combine_breps(a, b) })
}

/// `body` combined with a `tool` made for it: [`boolean`], the history of
/// the result told of `body` alone. What the tool leaves on the result is
/// new, not a piece of a body the caller has.
///
/// # Errors
///
/// As [`boolean`].
pub fn boolean_with_tool(
    operation: BoolOperation,
    body: &BRep,
    tool: BRep,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let made = tool.as_made();
        let step = made.step();
        let mut result = boolean(operation, body.clone(), made, None)?;
        result.follow_history(&step);
        Ok(result)
    })
}

/// Name `result` after the operands it was built from, as [`boolean`]
/// names its result under a tracking context: `target`'s unchanged
/// entities clear of every tool keep their names, the rest are named
/// by the operand entities they are pieces of, with their lineage.
/// For the partition's operations, whose results come from one target
/// and several tools ([`split`], [`nary_boolean`] with the target as
/// body 0, [`ops::imprint::imprint`]); a split's kept pieces are named
/// together, as one body, so their names stay distinct.
///
/// ```
/// use popkern_bool::{SetExpr, BoolOptions, nary_boolean, name_from_operands};
/// use popkern_core::{geometry::Transform3, history::TrackingContext};
/// use popkern_core::{naming::OperationId, tolerance::Tolerance, topology::BRep};
///
/// let tol = Tolerance::default();
/// let a = BRep::unit_cube().unwrap();
/// let b = BRep::unit_cube()
///     .unwrap()
///     .transform(&Transform3::translation(0.5, 0.5, 0.5))
///     .unwrap();
/// let mut body = nary_boolean(&[&a, &b], &SetExpr::Any, &BoolOptions::default()).unwrap();
/// let mut tracking = TrackingContext::new(OperationId(7));
/// name_from_operands(&mut body, &a, &[&b], &tol, &mut tracking);
/// assert!(body.faces.values().all(|f| f.name.is_some()));
/// ```
pub fn name_from_operands(
    result: &mut BRep,
    target: &BRep,
    tools: &[&BRep],
    tolerance: &Tolerance,
    tracking: &mut TrackingContext,
) {
    entity_naming_result::name_result(result, target, tools, tracking, tolerance);
}

/// Compute the union of two solids (A ∪ B), consuming both inputs.
///
/// Equivalent to `boolean(BoolOperation::Union, a, b, tracking)`.
pub fn union(a: BRep, b: BRep, tracking: Option<&mut TrackingContext>) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean(BoolOperation::Union, a, b, tracking) })
}

/// Compute the intersection of two solids (A ∩ B), consuming both inputs.
///
/// Equivalent to `boolean(BoolOperation::Intersection, a, b, tracking)`.
pub fn intersection(
    a: BRep,
    b: BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean(BoolOperation::Intersection, a, b, tracking) })
}

/// Subtract `b` from `a` (A − B), consuming both inputs.
///
/// Equivalent to `boolean(BoolOperation::Subtraction, a, b, tracking)`.
pub fn subtraction(
    a: BRep,
    b: BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean(BoolOperation::Subtraction, a, b, tracking) })
}

/// Perform a boolean operation and return per-phase telemetry alongside the result.
///
/// Identical to [`boolean`] but populates a [`BoolDiagnostics`] with
/// [`PhaseMetric`](crate::error::PhaseMetric) samples for each pipeline stage
/// (intersection, merge, validation) and the operands' touches. Use
/// this entry point for performance regression detection and tooling that
/// needs to attribute time to specific phases.
///
/// # Arguments
///
/// * `op` — the boolean set operation.
/// * `a`, `b` — operand solids (cloned).
/// * `tol` — geometric tolerance.
pub fn boolean_with_diagnostics(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
) -> Result<(BRep, BoolDiagnostics), BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        let mut metrics = Vec::new();
        let result = operation::execute_boolean_with_metrics(op, a, b, &tol, &mut metrics)?;
        let diagnostics = BoolDiagnostics {
            phase_metrics: metrics,
            contacts: diagnostics_contacts::operand_contacts(a, b, &tol),
            ..BoolDiagnostics::default()
        };
        Ok((result, diagnostics))
    })
}

/// Perform a boolean with cooperative cancellation support (§15) and
/// the structural "< 1 s clean termination" guarantee.
///
/// Behaves identically to [`boolean`] when the token never fires and
/// returns [`BoolError::Cancelled`] as soon as a cancellation request
/// is observed. The input model is unchanged.
///
/// The pipeline runs on a worker thread over private clones (PK-276,
/// the same detach-on-cancel layer as
/// `popkern_blend::fillet_edges_cancellable`): when the token fires,
/// this function returns immediately — the latency does not depend on
/// any stage's internal poll granularity. The abandoned worker
/// observes the token at its next stage-boundary poll, discards its
/// clones, and exits; completion wins a tie so a finished result is
/// never thrown away.
///
/// Pair this with [`cancellation::CancellationToken`] held by a UI
/// progress dialog or signal handler.
pub fn boolean_cancellable(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    cancel: &cancellation::CancellationToken,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        let (worker_a, worker_b, worker_token) = (a.clone(), b.clone(), cancel.clone());
        match popkern_core::cancellation::run_detach_on_cancel(cancel, move || {
            let mut metrics = Vec::new();
            operation::execute_boolean_observed(
                op,
                &worker_a,
                &worker_b,
                &tol,
                &mut metrics,
                Some(&worker_token),
                None,
            )
        }) {
            popkern_core::cancellation::DetachOutcome::Completed(result) => result,
            popkern_core::cancellation::DetachOutcome::Detached => Err(BoolError::Cancelled),
        }
    })
}

/// Perform a boolean and report progress through a [`progress::ProgressReporter`] (§15).
///
/// Behaves identically to [`boolean`] but invokes `reporter.on_phase`
/// after every pipeline stage with a [`progress::ProgressEvent`].
/// Combine with [`boolean_cancellable`] in your own wrapper if you
/// need both progress notifications and cancellation.
pub fn boolean_with_progress(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    reporter: &mut dyn progress::ProgressReporter,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        let mut metrics = Vec::new();
        operation::execute_boolean_observed(op, a, b, &tol, &mut metrics, None, Some(reporter))
    })
}

/// Wedge-matching trace gate (fragment-walk successor diagnostics).
pub(crate) fn trace_enabled_wedge() -> bool {
    popkern_core::trace::trace_enabled("wedge-match")
}

/// The axis-aligned boxes the boolean's face-pair prefilter uses, one
/// per face with surface geometry. A box must contain its face (an
/// under-covering box silently drops intersections); how tightly it
/// does decides how many face pairs reach surface intersection.
pub fn face_bounding_boxes(
    brep: &popkern_core::topology::BRep,
) -> Vec<(
    popkern_core::topology::FaceHandle,
    popkern_core::geometry::intersection::surface_subdivision::Aabb,
)> {
    intersect::compute_face_aabbs(brep)
}
