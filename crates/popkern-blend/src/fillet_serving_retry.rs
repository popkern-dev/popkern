//! PK-250 serving-boundary self-intersection retry for the fillet
//! pipeline — the wrapper every public fillet entry point calls.
//!
//! See [`fillet_edges_internal`] for the contract; the pipeline body
//! itself is [`crate::fillet_pipeline::fillet_edges_attempt`].

use std::collections::BTreeSet;

use popkern_core::attempt::Climb;
use popkern_core::history::TrackingContext;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, VertexHandle};

use crate::error::BlendError;
use crate::fillet_pipeline::fillet_edges_attempt;
use crate::types::{BlendResult, FilletOptions, FilletSpec, ServingSelfIntersectionRetry};
use crate::{cancellation, progress};

#[path = "fillet_serving_retry_probes.rs"]
mod probes;
#[path = "fillet_serving_score.rs"]
mod score;
use probes::{
    served_direct_apex_creases, served_direct_apex_self_intersections,
    served_direct_apex_unbounded_trims, serving_shape_declined_corners,
};
use score::serve_score;

popkern_core::ladder! {
    /// Which corners the direct apex may claim. The better body serves,
    /// so neither pass is weaker by its place.
    enum FilletRung: "whole fillet", equal {
        /// Every corner promotion gives it.
        Promoted => "direct apex where promoted",
        /// Not the corners it served badly.
        Excluded => "direct apex excluded at the corners it served badly",
    }
}

/// Entry for [`fillet_edges`] + cancellable/progress variants: one
/// pipeline attempt, then the PK-250 serving-boundary check: each
/// served direct-apex corner region must be free of face-face
/// self-intersection (measured AFTER every tail pass; a mid-pipeline
/// check is premature by the PK-165/PK-220 lessons and flipped 20
/// clean serving fixtures when tried), and, since PK-260, no corner
/// may carry a recorded serving-shape decline (the mid-pipeline
/// fallback serves a degraded vertex-blend body built on
/// direct-apex-convention anchors). Either trigger forces ONE re-run
/// with the affected vertices excluded from direct-apex promotion so
/// the vertex-blend dispatch serves those corners from clean vertex-blend
/// anchors; the retry is recorded on the repair report. A failing
/// retry keeps the first result: never serve worse than the
/// measured first pass. A first pass the served-body gate declined gets
/// the same re-run (PK-533): the gate fires inside the attempt, so without
/// it the decline pre-empted the very re-run that serves those corners
/// clean. A cancelled re-run is a cancel.
///
/// Each pass names its result in a tracking context of its own, and only
/// the served one's reaches the caller's.
fn fillet_edges_serving(
    brep: &BRep,
    specs: &[FilletSpec],
    options: &FilletOptions,
    tolerance: Tolerance,
    tracking: Option<&mut TrackingContext>,
    cancel: Option<&cancellation::CancellationToken>,
    mut reporter: Option<&mut dyn progress::ProgressReporter>,
) -> Result<BlendResult, BlendError> {
    let untouched = tracking.as_deref().cloned();
    let mut pass = |excluded: &BTreeSet<VertexHandle>, gated: &mut Vec<_>| {
        let mut names = untouched.clone();
        let result = fillet_edges_attempt(
            brep,
            specs,
            options,
            tolerance,
            &mut names.as_mut(),
            cancel,
            &mut reporter,
            excluded,
            gated,
        );
        result.map(|result| Pass { result, names })
    };
    let mut first: Option<Result<FirstPass, (BlendError, Corners)>> = None;
    let mut climb = Climb::new(&FilletRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            FilletRung::Promoted => {
                let mut gated = Vec::new();
                match pass(&BTreeSet::new(), &mut gated) {
                    Ok(served) => {
                        let offence = if options.serving_self_intersection_retry {
                            Offence::of(&served.result)
                        } else {
                            Offence::default()
                        };
                        if offence.is_none() {
                            climb.served();
                            return Ok(served.into_result(tracking));
                        }
                        climb.held();
                        first = Some(Ok(FirstPass { served, offence }));
                    }
                    Err(error)
                        if options.serving_self_intersection_retry
                            && !gated.is_empty()
                            && !matches!(error, BlendError::Cancelled) =>
                    {
                        climb.declined(error.to_string());
                        first = Some(Err((error, gated)));
                    }
                    Err(error) => return climb.settle(Err(error)),
                }
            }
            FilletRung::Excluded => {
                let excluded = match &first {
                    Some(Ok(first)) => first.offence.vertices(),
                    Some(Err((_, gated))) => gated.iter().map(|(vertex, _)| *vertex).collect(),
                    None => BTreeSet::new(),
                };
                // PK-251's in-place footprint repair used to run here. Retired
                // (PK-823): across 82 cube and pyramid corners it cleared its own
                // region on 12, and on every one the recheck refused the repaired
                // body and this exclusion re-run served the corner anyway: its up
                // to 64 rounds of pair intersection were always discarded.
                let mut retried = match pass(&excluded, &mut Vec::new()) {
                    Ok(retried) => retried,
                    Err(BlendError::Cancelled) => {
                        return climb.settle(Err(BlendError::Cancelled));
                    }
                    Err(error) => {
                        climb.declined(error.to_string());
                        continue;
                    }
                };
                match first.take() {
                    Some(Ok(mut first)) => {
                        climb.held();
                        let (keep_retry, records) =
                            first.offence.judge(&first.served.result, &retried.result);
                        let (rung, kept) = if keep_retry {
                            (FilletRung::Excluded, &mut retried)
                        } else {
                            (FilletRung::Promoted, &mut first.served)
                        };
                        climb.choose(rung);
                        kept.result.repair_report.serving_self_intersection_retries = records;
                        let kept = if keep_retry { retried } else { first.served };
                        return Ok(kept.into_result(tracking));
                    }
                    Some(Err((_, gated))) => {
                        climb.served();
                        retried
                            .result
                            .repair_report
                            .serving_self_intersection_retries =
                            retry_records(gated, "; exclusion retry served");
                        return Ok(retried.into_result(tracking));
                    }
                    None => {
                        climb.served();
                        return Ok(retried.into_result(tracking));
                    }
                }
            }
        }
    }
    // The re-run did not serve: the first pass stands, whatever it was.
    match first {
        Some(Ok(first)) => {
            climb.choose(FilletRung::Promoted);
            Ok(first.served.into_result(tracking))
        }
        Some(Err((declined, _))) => Err(declined),
        None => Err(climb.exhausted().into()),
    }
}

/// Corners and what was measured at each.
type Corners = Vec<(VertexHandle, String)>;

/// One pass's body and the names it minted.
struct Pass {
    result: BlendResult,
    names: Option<TrackingContext>,
}

impl Pass {
    /// The body, its names handed to the caller's context.
    fn into_result(self, tracking: Option<&mut TrackingContext>) -> BlendResult {
        if let (Some(tracking), Some(names)) = (tracking, self.names) {
            *tracking = names;
        }
        self.result
    }
}

/// A first pass that built a body with badly served corners.
struct FirstPass {
    served: Pass,
    offence: Offence,
}

/// The corners a pass's direct apex served badly.
#[derive(Default)]
struct Offence {
    /// Its faces cross each other there.
    crossing: Corners,
    /// PK-260: the corner's own shape declined. The mid-pipeline fallback
    /// runs the vertex-blend builder on direct-apex-convention anchors and
    /// serves a degraded body (measured 8.5e-2 edge/surface deviations on
    /// the oblique base-corner class); excluding the corner BEFORE anchor
    /// splitting re-places perp-walk anchors and the vertex-blend dispatch
    /// serves clean.
    declined: Corners,
}

impl Offence {
    fn of(result: &BlendResult) -> Self {
        let crossing = served_direct_apex_self_intersections(result);
        let mut declined = serving_shape_declined_corners(result);
        declined.extend(served_direct_apex_unbounded_trims(result));
        declined.extend(served_direct_apex_creases(result));
        Self { crossing, declined }
    }

    fn is_none(&self) -> bool {
        self.crossing.is_empty() && self.declined.is_empty()
    }

    fn vertices(&self) -> BTreeSet<VertexHandle> {
        let corners = self.crossing.iter().chain(&self.declined);
        corners.map(|(vertex, _)| *vertex).collect()
    }

    /// Whether the re-run is the better serve (PK-258), and the record of
    /// it at each corner.
    ///
    /// Crossing-freedom is the hard floor (a self-intersecting body cannot
    /// pass the PK-165 serving gate, so no quality number buys it back;
    /// measured: the recordless modify fixture shipped a 9v3x7v5 crossing
    /// when bars outranked validity); served cap-outer quality decides
    /// between validity-EQUAL candidates, where the blind pre-contract
    /// adoption traded a g1 0.755 vertex-blend fan for a served direct cap
    /// without ever measuring either. Ties adopt the retry. An
    /// unmeasurable candidate (no served corner faces) fails the bars and
    /// ranks worst on quality: quality claims need evidence. A
    /// serving-shape decline counts against the validity floor exactly
    /// like a crossing: the declined corner's construction failed its
    /// postconditions and the mid-pipeline fallback body is degraded.
    fn judge(
        &mut self,
        first: &BlendResult,
        retried: &BlendResult,
    ) -> (bool, Vec<ServingSelfIntersectionRetry>) {
        let excluded = self.vertices();
        let first_score = serve_score(first, &excluded, true);
        let offending = served_direct_apex_self_intersections(retried);
        let mut declined = serving_shape_declined_corners(retried);
        declined.extend(served_direct_apex_unbounded_trims(retried));
        let retried_score = serve_score(
            retried,
            &excluded,
            !offending.is_empty() || !declined.is_empty(),
        );
        let adopt_retry = retried_score >= first_score;
        let verdict = format!(
            "; keep-better: first (bars={}, crossing_free={}, g0={:.3e}, g1={:.3e}) vs \
             retry (bars={}, crossing_free={}, g0={:.3e}, g1={:.3e}) -> {}",
            first_score.meets_bars,
            first_score.crossing_free,
            first_score.worst_g0,
            first_score.worst_g1,
            retried_score.meets_bars,
            retried_score.crossing_free,
            retried_score.worst_g0,
            retried_score.worst_g1,
            if adopt_retry { "retry" } else { "first" }
        );
        let mut corners = std::mem::take(&mut self.crossing);
        corners.append(&mut self.declined);
        (adopt_retry, retry_records(corners, &verdict))
    }
}

/// The report's record of a re-run, one per corner it was for.
fn retry_records(corners: Corners, verdict: &str) -> Vec<ServingSelfIntersectionRetry> {
    corners
        .into_iter()
        .map(|(vertex, detail)| ServingSelfIntersectionRetry {
            vertex,
            detail: format!("{detail}{verdict}"),
        })
        .collect()
}

/// [`fillet_edges_serving`] plus the result's setback-corner
/// compatibility record (PK-575): for every committed setback cap, how
/// well the two neighbours its boundary turns between agree at each
/// corner, against the commercial gates.
pub(crate) fn fillet_edges_internal(
    brep: &BRep,
    specs: &[FilletSpec],
    options: &FilletOptions,
    tolerance: Tolerance,
    tracking: Option<&mut TrackingContext>,
    cancel: Option<&cancellation::CancellationToken>,
    reporter: Option<&mut dyn progress::ProgressReporter>,
) -> Result<BlendResult, BlendError> {
    // Every stage works on copies of this one, so what each says of its
    // faces is said of the caller's body.
    let started = brep.clone().as_result();
    let operand = brep;
    let brep = &started;
    // A sheet's free boundary ends the strip in an open cap (PK-530).
    brep.require_kind(
        "fillet",
        &[
            popkern_core::topology::BodyKind::Solid,
            popkern_core::topology::BodyKind::Sheet,
        ],
    )?;
    let filleted: Vec<_> = specs.iter().map(|s| s.edge).collect();
    brep.require_no_pinch_use("fillet", Some(&edge_ends(brep, &filleted)))?;
    options
        .corner_setback
        .validate(brep, &filleted, &options.vertex_mode, options.corner_cap)?;
    let mut result =
        fillet_edges_serving(brep, specs, options, tolerance, tracking, cancel, reporter)?;
    if options.corner_cap.construction == crate::CornerConstruction::RollingBall {
        // PK-861: eligible corners trade their setback cap for the ball.
        crate::rolling_ball_corner::settle_rolling_ball_corners(
            &mut result,
            &tolerance,
            options.corner_cap.strict,
        )
        .map_err(|(vertex, reason)| {
            let edge = specs.first().map(|s| s.edge).unwrap_or_default();
            BlendError::partial_failure(
                specs.len(),
                brep.clone(),
                vec![(
                    edge,
                    crate::error::BlendFailure::CornerCapUnavailable {
                        vertex,
                        construction: crate::CornerConstruction::RollingBall,
                        reason,
                        location: brep.vertices.get(vertex).map(|v| v.position),
                    },
                )],
            )
        })?;
    }
    let caps: Vec<_> = result
        .corner_patches
        .iter()
        .filter(|p| p.setback_cap)
        .map(|p| p.face)
        .collect();
    if !caps.is_empty() {
        result.repair_report.setback_corners =
            crate::setback_corner_compatibility::setback_corner_compatibility(
                &result.brep,
                &caps,
                &crate::blend_continuity_evidence::ContinuityGates::commercial(),
            );
        result.repair_report.setback_rims =
            crate::setback_rim_landing::setback_rim_landing(&result.brep, &caps);
    }
    result.brep.answer_for("fillet", &[operand]);
    Ok(result)
}

/// The end vertices of `edges`.
pub(crate) fn edge_ends(
    brep: &BRep,
    edges: &[popkern_core::topology::EdgeHandle],
) -> Vec<popkern_core::topology::VertexHandle> {
    edges
        .iter()
        .filter_map(|&e| brep.edges.get(e))
        .filter_map(|e| brep.half_edges.get(e.half_edge))
        .flat_map(|h| {
            let mate = h
                .mate()
                .and_then(|m| brep.half_edges.get(m))
                .map(|m| m.origin);
            std::iter::once(h.origin).chain(mate)
        })
        .collect()
}

#[cfg(test)]
#[path = "fillet_serving_retry_tests.rs"]
mod tests;
