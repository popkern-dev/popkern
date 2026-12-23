//! Closing one corner where fillets meet: the climb of `CornerRung`, and
//! what it leaves for the passes after it.

use popkern_core::attempt::{AttemptsExhausted, Budget, Climb, Rung};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

use super::blend_insert::{CornerBuild, PatchFamilies};
use super::corner_ladders::{CornerAsk, CornerOrders, CornerRung};
use super::route_decision::{ApexRouteDecisionInput, apex_route_decision};
use super::*;
use crate::blend_warnings::trace_smooth_blend_mitred_fallback as trace_mitred;
use crate::error::{BlendFailure, BlendWarning};
use crate::types::VertexMode;

/// Per corner, its boundary and the faces over it, for the wire passes.
pub(super) type BoundaryFaceJobs = Vec<(crate::blend::BlendBoundary, Vec<FaceHandle>)>;

/// Close `climb`'s attempt on `reason`: a spent budget settles it, any
/// other reason leaves the next rung.
pub(super) fn close_attempt(climb: &mut Climb<CornerRung>, budget: &Budget, reason: &str) {
    match budget.refused() {
        Some(spent) => climb.answered(spent),
        None => climb.declined(reason.to_string()),
    }
}

/// One corner and what the request says of it.
pub(super) struct Corner<'a> {
    /// The body before any fillet was cut in.
    pub input: &'a BRep,
    pub vertex: VertexHandle,
    pub edge_indices: &'a [usize],
    pub edge_geometries: &'a [EdgeGeometry],
    pub tolerance: &'a Tolerance,
    pub requested_continuity: crate::types::ContinuityLevel,
    pub patches: PatchFamilies,
    pub classification: crate::vertex_classifier::VertexBlendClassification,
    pub cap_presolve: Option<&'a setback_cap_presolve::SetbackCapPresolveEntry>,
    pub corner_cap: crate::types::CornerCapPreference,
    pub corner_setback: &'a crate::types::CornerSetback,
    /// Whether the direct apex is this corner's first rung. PK-192: three
    /// fillets are its own and never reach the spline caps (measured
    /// against releasing them: pns_low_valence_gates.rs).
    pub direct_apex: bool,
    /// Whether the caller asked for it at every corner.
    pub use_direct_apex_construction: bool,
    pub descendants: &'a popkern_math::hash::FastHashMap<EdgeHandle, Vec<EdgeHandle>>,
}

/// What closing corners adds to the operation's result.
pub(super) struct CornerSinks<'a> {
    pub failures: &'a mut Vec<(EdgeHandle, BlendFailure)>,
    pub warnings: &'a mut Vec<(EdgeHandle, BlendWarning)>,
    pub corner_patches: &'a mut Vec<crate::types::CornerPatchInfo>,
    pub repair_report: &'a mut crate::types::BlendRepairReport,
    pub unresolved_corners: &'a mut Vec<corner_resolution::UnresolvedCorner>,
    pub late_wire_jobs: &'a mut BoundaryFaceJobs,
    pub support_seam_jobs: &'a mut BoundaryFaceJobs,
    pub direct_apex_built_faces: &'a mut Vec<FaceHandle>,
}

/// Close `corner` by the first of its rungs that serves.
///
/// # Errors
/// [`AttemptsExhausted`] when the corner's budget is spent.
pub(super) fn close_corner(
    corner: &Corner<'_>,
    result: &mut BRep,
    sinks: &mut CornerSinks<'_>,
) -> Result<(), AttemptsExhausted> {
    let &Corner {
        input: brep,
        vertex,
        edge_indices,
        edge_geometries,
        tolerance,
        ..
    } = corner;
    let request = blend_insert_setback_user::CornerRequest::at(
        corner.corner_cap,
        corner.corner_setback,
        vertex,
        (edge_indices, edge_geometries),
        brep,
    );
    let orders = CornerOrders::of(CornerAsk {
        cap: corner.corner_cap,
        continuity: corner.requested_continuity,
        user_setback: request.user.is_some(),
    });
    let mut budget = orders.budget(edge_indices.len());
    let mut climb = Climb::new(if corner.direct_apex {
        &CornerRung::ALL
    } else {
        &CornerRung::ALL[1..]
    });
    let mut direct_apex_fell_back_to_vertex_blend = false;
    if climb.next_is(CornerRung::DirectApex) {
        budget.spend(CornerRung::LADDER)?;
        climb.next_rung();
        if direct_apex(corner, result, sinks, &mut climb) {
            return Ok(());
        }
        direct_apex_fell_back_to_vertex_blend = true;
    }
    if !corner.direct_apex {
        sinks
            .repair_report
            .apex_routes
            .push(route_decision::vertex_blend_dispatch_route(
                vertex,
                edge_indices,
                edge_geometries,
            ));
    }

    // PK-516: the star the corner owned before the vertex
    // blend touched it — the territory the exit gate
    // measures if no corner blend is built here.
    let corner_star = corner_resolution::record_unresolved_corner(
        result,
        vertex,
        edge_geometries[edge_indices[0]].analysis.edge,
        corner_resolution::UnresolvedCornerCause::AllOrNothingRollback(Vec::new()),
    );
    let build = CornerBuild {
        vertex,
        edge_indices,
        edge_geometries,
        tolerance,
        requested_continuity: corner.requested_continuity,
        patches: corner.patches,
        classification: corner.classification,
        cap_presolve: corner.cap_presolve,
        corner: &request,
        orders: &orders,
    };
    let closed = blend_insert::insert_vertex_blend(result, &build, &mut climb, &mut budget);
    // Whatever is left of the ladder is the mitre.
    while let Some(rung) = climb.next_rung() {
        match rung {
            CornerRung::Mitre => climb.served(),
            _ => climb.skipped("the corner could not be opened"),
        }
    }
    if let Some(spent) = budget.refused() {
        return Err(spent);
    }
    match closed {
        Ok((infos, boundary_opt, diagnostics)) => {
            sinks
                .failures
                .extend(corner_cap_preference::strict_decline_failure(
                    brep,
                    &diagnostics,
                    edge_geometries[edge_indices[0]].analysis.edge,
                ));
            if infos.is_empty() {
                let verdicts = corner_resolution::route_decline_verdicts(&diagnostics);
                sinks
                    .unresolved_corners
                    .extend(corner_star.map(|mut corner| {
                        corner.cause =
                            corner_resolution::UnresolvedCornerCause::AllOrNothingRollback(
                                verdicts,
                            );
                        corner
                    }));
            }
            sinks.repair_report.apex_diagnostics.extend(diagnostics);
            route_decision::record_vertex_blend_serve_on_route(
                result,
                sinks.repair_report,
                vertex,
                infos.iter().map(|info| info.face).collect(),
                direct_apex_fell_back_to_vertex_blend,
            );
            for emit in [
                bridge_warnings::emit_bridge_fallback_warnings,
                bridge_warnings::emit_tangent_corner_warning,
                bridge_warnings::emit_overlap_remediation_warning,
                bridge_warnings::emit_corner_continuity_relaxed_warning,
                bridge_warnings::emit_empty_blend_mitred_warning,
            ] {
                emit(
                    &infos,
                    vertex,
                    edge_indices,
                    edge_geometries,
                    sinks.warnings,
                );
            }
            if let Some(b) = boundary_opt {
                let face_handles: Vec<_> = infos.iter().map(|cp| cp.face).collect();
                if !face_handles.is_empty() {
                    sinks
                        .support_seam_jobs
                        .push((b.clone(), face_handles.clone()));
                }
                if b.sphere_fit_substituted {
                    sinks.late_wire_jobs.push((b, face_handles));
                }
            }
            sinks.corner_patches.extend(infos);
        }
        Err(err) => {
            trace_mitred(vertex, &err);
            sinks
                .unresolved_corners
                .extend(corner_star.map(|mut corner| {
                    corner.cause =
                        corner_resolution::UnresolvedCornerCause::SmoothBlendDeclined(err.clone());
                    corner
                }));
            let edge_idx = edge_indices[0];
            if edge_idx < edge_geometries.len() {
                sinks.warnings.push((
                    edge_geometries[edge_idx].analysis.edge,
                    BlendWarning::VertexModeFallback {
                        requested: VertexMode::Smooth,
                        actual: VertexMode::Mitred,
                        vertex: Some(vertex),
                    },
                ));
            }
        }
    }
    Ok(())
}

/// Build the apex straight from the fillets' boundary; whether it served.
/// A decline leaves the body as it was.
fn direct_apex(
    corner: &Corner<'_>,
    result: &mut BRep,
    sinks: &mut CornerSinks<'_>,
    climb: &mut Climb<CornerRung>,
) -> bool {
    let &Corner {
        vertex,
        edge_indices,
        edge_geometries,
        ..
    } = corner;
    #[cfg(debug_assertions)]
    let before = result.content_digest();
    match direct_apex_dispatch::try_direct_apex_construction(
        result,
        vertex,
        edge_indices,
        edge_geometries,
        corner.descendants,
        corner.tolerance,
        !corner.use_direct_apex_construction,
    ) {
        Ok(success) => {
            sinks
                .repair_report
                .apex_routes
                .push(apex_route_decision(ApexRouteDecisionInput {
                    vertex,
                    edge_indices,
                    edge_geometries,
                    route: crate::types::ApexConstructionRoute::DirectApex,
                    built_faces: success.built_faces.clone(),
                    corner_patch_count: success.corner_patches.len(),
                    exact_boundary_sector_count: success.exact_boundary_sector_count,
                    exact_boundary_prepared_curve_count: success
                        .exact_boundary_prepared_curve_count,
                    exact_boundary_inner_spoke_count: success.exact_boundary_inner_spoke_count,
                    exact_boundary_ribbon_count: success.exact_boundary_ribbon_count,
                    exact_boundary_solved_surface_count: success
                        .exact_boundary_solved_surface_count,
                    exact_boundary_pcurve_pair_count: success.exact_boundary_pcurve_pair_count,
                    exact_boundary_performance: success.exact_boundary_performance.clone(),
                    exact_boundary_report: success
                        .exact_boundary_report
                        .clone()
                        .with_route_label("direct_apex"),
                    fallback_reason: None,
                }));
            sinks
                .repair_report
                .apex_diagnostics
                .extend(success.diagnostics);
            sinks.direct_apex_built_faces.extend(success.built_faces);
            sinks.corner_patches.extend(success.corner_patches);
            climb.served();
            true
        }
        Err(error) => {
            #[cfg(debug_assertions)]
            debug_assert_eq!(
                before,
                result.content_digest(),
                "a declined direct apex left the corner changed: {}",
                error.reason
            );
            let warn_edge = edge_geometries[edge_indices[0]].analysis.edge;
            let reason = error.reason;
            climb.declined(reason.clone());
            sinks
                .repair_report
                .apex_diagnostics
                .extend(error.diagnostics);
            sinks
                .repair_report
                .apex_routes
                .push(route_decision::direct_apex_fallback_route(
                    vertex,
                    edge_indices,
                    edge_geometries,
                    reason.clone(),
                ));
            sinks.warnings.push((
                warn_edge,
                BlendWarning::DirectApexFellBackToVertexBlend { vertex, reason },
            ));
            false
        }
    }
}
