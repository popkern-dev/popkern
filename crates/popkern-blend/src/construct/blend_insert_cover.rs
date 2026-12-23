//! The surface over a cut corner: the climb of `SurfaceRung`.

use popkern_core::attempt::{Budget, Climb, Rung};
use popkern_core::topology::{BRep, FaceHandle};

use super::blend_insert_diagnostics::{
    pns_dispatch_declined_diagnostic, rational_gregory_dispatch_declined_diagnostic,
    rational_gregory_dispatch_precondition_reason,
};
use super::blend_insert_three_quad_acceptance::record_fallback_cap_support_continuity;
use super::{
    CornerBuild, InsertVertexBlendOutput, blend_insert_pns_acceptance,
    blend_insert_three_quad_acceptance, normalize_underresolved_face_loop_to_n,
};
use crate::blend::BlendBoundary;
use crate::construct::corner_ladders::SurfaceRung;
use crate::construct::poke_hex::face_has_2n_outer_half_edges;
use crate::construct::three_quad_apply::{
    ThreeQuadFailure, apply_three_quad_decomposition_to_blend,
};
use crate::types::{ApexConstructionDiagnostic, CornerPatchInfo};

/// A corner cut off, the cut one face.
pub(super) struct Cut<'a> {
    /// The body to go back to where the corner is not tiled whole.
    pub entry: Option<BRep>,
    pub blend_face: FaceHandle,
    pub fillet_surfaces: &'a [crate::fillet_surface::FilletSurfaceResult],
    pub ball_owned: bool,
    /// Whether the corner's sides suit rational Gregory patches.
    pub compatible: bool,
    pub n_gon_boundary: Option<BlendBoundary>,
    pub blend_boundary: BlendBoundary,
    /// The one patch the cut was given.
    pub base_patch: CornerPatchInfo,
}

/// Give the cut the first surface that is accepted. No patches: none was,
/// and the corner is back as it was.
pub(super) fn cover(
    brep: &mut BRep,
    build: &CornerBuild<'_>,
    cut: Cut<'_>,
    mut diagnostics: Vec<ApexConstructionDiagnostic>,
    budget: &mut Budget,
) -> Result<InsertVertexBlendOutput, String> {
    let &CornerBuild {
        vertex,
        edge_indices,
        classification,
        patches: families,
        ..
    } = build;
    let Cut {
        entry,
        blend_face,
        fillet_surfaces: fillet_surfaces_pre,
        ball_owned,
        compatible,
        n_gon_boundary,
        blend_boundary,
        mut base_patch,
    } = cut;
    let n_sides = edge_indices.len();
    let dispatch_boundary = n_gon_boundary.as_ref().unwrap_or(&blend_boundary);
    // A Gregory tiling folded over itself.
    let mut overlapped = false;
    let mut climb = Climb::new(SurfaceRung::order(n_sides));
    while let Some(rung) = climb.next_rung() {
        if let Err(spent) = budget.spend(SurfaceRung::LADDER) {
            climb.answered(spent);
            return Err(spent.to_string());
        }
        match rung {
            SurfaceRung::Pns => {
                // Record WHY the PnS route was not entered. Until this existed, a
                // corner that failed the boundary preconditions was
                // indistinguishable from one where PnS was never enabled — both
                // produced zero diagnostics — which is precisely what hid the
                // n=3 / n=4 dispatch gap.
                if n_sides >= crate::blend::pns_promote::PNS_MIN_VALENCE {
                    let segments = n_gon_boundary.as_ref().map(|b| b.segments.len());
                    let precondition_failure = match segments {
                        None => Some("no_n_gon_boundary".to_string()),
                        Some(len) if len != 2 * n_sides => {
                            Some(format!("segment_count={len}, expected={}", 2 * n_sides))
                        }
                        Some(_) => None,
                    };
                    if let Some(detail) = precondition_failure {
                        diagnostics.push(pns_dispatch_declined_diagnostic(
                            n_sides,
                            "precondition_failed",
                            Some(detail),
                        ));
                    }
                }

                if n_sides >= crate::blend::pns_promote::PNS_MIN_VALENCE
                    && let Some(boundary) = n_gon_boundary.as_ref()
                    && boundary.segments.len() == 2 * n_sides
                    && let Some(patches) =
                        blend_insert_pns_acceptance::try_pns_dispatch_with_acceptance(
                            blend_insert_pns_acceptance::PnsDispatchAcceptanceInput {
                                brep,
                                blend_face,
                                boundary,
                                fillet_surfaces: fillet_surfaces_pre,
                                vertex,
                                classification,
                                n_sides,
                                diagnostics: &mut diagnostics,
                            },
                        )
                {
                    climb.served();
                    return Ok((patches, n_gon_boundary, Vec::new()));
                }
                climb.declined("no spline cap was accepted");
            }
            SurfaceRung::RationalGregory => {
                if families.rational
                    && families.kp_polar
                    && compatible
                    && n_sides >= 5
                    && dispatch_boundary.segments.len() == 2 * n_sides
                    && !crate::construct::poke_hex::face_has_2n_outer_half_edges_with(
                        brep,
                        blend_face,
                        n_sides,
                        dispatch_boundary.sphere_fit_substituted,
                    )
                    && let Err(reason) =
                        normalize_underresolved_face_loop_to_n(brep, blend_face, n_sides)
                {
                    diagnostics.push(rational_gregory_dispatch_declined_diagnostic(
                        n_sides,
                        "normalization_failed",
                        Some(reason),
                    ));
                }

                // PK-222: N = 3 corners whose the cross-face kef pass collapsed the arc+bridge
                // pairs carry the physical N-half-edge loop — demanding the 2N
                // form starved the rational dispatch (polar-NURBS heuristic at
                // g0 ~ 0.2). The N-form arm is new dispatch reach with no fixture
                // history, so its commits must pass the same cap/support
                // acceptance the N >= 5 routes answer to; 2N keeps its historical
                // unconditional acceptance.
                let accept_n3_he = n_sides == 3 && !ball_owned;
                let n3_n_form_route =
                    accept_n3_he && !face_has_2n_outer_half_edges(brep, blend_face, n_sides);
                let rational_dispatch_preconditions_met = dispatch_boundary.segments.len()
                    == 2 * n_sides
                    && crate::construct::poke_hex::face_has_2n_outer_half_edges_with_n3(
                        brep,
                        blend_face,
                        n_sides,
                        dispatch_boundary.sphere_fit_substituted,
                        accept_n3_he,
                    );
                // Record WHY dispatch didn't apply for ANY rational route (was
                // polar-gated: pyramid4_mixed binonic bailed with zero diagnostics
                // while its fallback cap shipped at g0 = 1.34).
                if families.rational && compatible && !rational_dispatch_preconditions_met {
                    diagnostics.push(rational_gregory_dispatch_declined_diagnostic(
                        n_sides,
                        "precondition_failed",
                        Some(rational_gregory_dispatch_precondition_reason(
                            brep,
                            blend_face,
                            n_sides,
                            dispatch_boundary,
                            accept_n3_he,
                        )),
                    ));
                }

                if !(families.rational && compatible && rational_dispatch_preconditions_met) {
                    climb.skipped("the cut does not suit Gregory patches");
                    continue;
                }
                let three_quad_snapshot = brep.clone();
                match apply_three_quad_decomposition_to_blend(
                    brep,
                    blend_face,
                    dispatch_boundary,
                    fillet_surfaces_pre,
                    vertex,
                    edge_indices.len(),
                    classification,
                    families.deg5,
                    families.biquintic_full,
                    families.biseptic,
                    families.two_stripe,
                    families.kp_binonic,
                    families.kp_polar,
                ) {
                    Ok(result) => {
                        match blend_insert_three_quad_acceptance::accept_three_quad_result(
                            brep,
                            result,
                            n_sides,
                            n3_n_form_route,
                        ) {
                            blend_insert_three_quad_acceptance::ThreeQuadAcceptance::Accepted(
                                result,
                            ) => {
                                diagnostics.extend(result.diagnostics);
                                climb.served();
                                return Ok((
                                    result.patches,
                                    Some(dispatch_boundary.clone()),
                                    diagnostics,
                                ));
                            }
                            blend_insert_three_quad_acceptance::ThreeQuadAcceptance::Declined(
                                decline_diagnostics,
                            ) => {
                                diagnostics.extend(decline_diagnostics);
                                *brep = three_quad_snapshot;
                            }
                        }
                    }
                    Err(ThreeQuadFailure::Overlap) => {
                        *brep = three_quad_snapshot;
                        diagnostics.push(rational_gregory_dispatch_declined_diagnostic(
                            n_sides,
                            "self_intersection_overlap",
                            None,
                        ));
                        overlapped = true;
                    }
                    Err(ThreeQuadFailure::Other(reason)) => {
                        *brep = three_quad_snapshot;
                        diagnostics.push(rational_gregory_dispatch_declined_diagnostic(
                            n_sides,
                            "construction_error",
                            Some(reason),
                        ));
                    }
                }
                climb.declined("no Gregory tiling was accepted");
            }
            SurfaceRung::BasePatch => {
                climb.served();
                if overlapped {
                    base_patch.overlap_remediated = true;
                    let boundary = dispatch_boundary.clone();
                    return Ok((vec![base_patch], Some(boundary), diagnostics));
                }
                record_fallback_cap_support_continuity(brep, base_patch.face, &mut diagnostics);
                return Ok((vec![base_patch], n_gon_boundary, diagnostics));
            }
        }
    }
    // PK-089: no route produced an accepted N-patch tiling: the corner is
    // restored (mitred) instead of shipping the partial base patch. The
    // dispatch-decline diagnostics above record why; the caller records
    // the vertex-mode fallback warning.
    let Some(entry) = entry else {
        return Err(climb.exhausted().to_string());
    };
    *brep = entry;
    if !overlapped {
        diagnostics.push(rational_gregory_dispatch_declined_diagnostic(
            n_sides,
            "n5_all_or_nothing_rollback",
            None,
        ));
    }
    Ok((Vec::new(), None, diagnostics))
}
