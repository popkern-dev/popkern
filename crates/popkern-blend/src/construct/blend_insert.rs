//! Vertex blend face insertion into BRep topology.

use popkern_core::attempt::{Budget, Climb, Rung};
use popkern_core::geometry::surface::SurfaceOnFace;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, VertexHandle};

use crate::blend;
use crate::blend::BlendBoundary;
use crate::construct::EdgeGeometry;
use crate::construct::blend_topo::{
    build_fillet_surface_list, collect_faces_around_vertex, repair_vertex_outgoing,
};
use crate::construct::corner_climb::close_attempt;
use crate::construct::corner_ladders::{CornerOrders, CornerRung};
use crate::construct::poke_hex::face_has_2n_outer_half_edges;

#[path = "blend_insert_cross_face.rs"]
mod blend_insert_cross_face;
#[path = "blend_insert_diagnostics.rs"]
mod blend_insert_diagnostics;
#[path = "blend_insert_pns_acceptance.rs"]
mod blend_insert_pns_acceptance;
#[path = "blend_insert_ring_rung.rs"]
mod blend_insert_ring_rung;
#[path = "blend_insert_setback_rung.rs"]
mod blend_insert_setback_rung;
#[path = "blend_insert_support_cell_acceptance.rs"]
mod blend_insert_support_cell_acceptance;
#[path = "blend_insert_surface.rs"]
mod blend_insert_surface;
#[path = "blend_insert_three_quad_acceptance.rs"]
mod blend_insert_three_quad_acceptance;
#[path = "blend_insert_topology.rs"]
mod blend_insert_topology;
#[path = "blend_insert_cover.rs"]
mod cover;
use crate::construct::direct_apex_promotion::cylinder_axes_mutually_orthogonal;
use crate::types::{
    ApexConstructionDiagnostic, ContinuityLevel, CornerMethod, CornerPatchInfo, VertexMode,
};
use crate::vertex_classifier::VertexBlendClassification;
pub(crate) use blend_insert_cross_face::kef_cross_face_v_edges;
use blend_insert_setback_rung::CapsOutcome;
use blend_insert_surface::{assign_blend_surface, corner_radii_uniform, sphere_owns_corner};
pub(crate) use blend_insert_surface::{reclassify_corner_methods, setback_min_n_for};
pub(crate) use blend_insert_topology::{kev_v_bridge, remove_orphaned_vertex};
use blend_insert_topology::{normalize_underresolved_face_loop_to_n, split_corner_triangles};

type InsertVertexBlendOutput = (
    Vec<CornerPatchInfo>,
    Option<BlendBoundary>,
    Vec<ApexConstructionDiagnostic>,
);

/// What closing one corner takes from the request and the fillets.
pub(crate) struct CornerBuild<'a> {
    pub vertex: VertexHandle,
    /// The fillets that meet here, as indices into `edge_geometries`.
    pub edge_indices: &'a [usize],
    pub edge_geometries: &'a [EdgeGeometry],
    pub tolerance: &'a Tolerance,
    pub requested_continuity: ContinuityLevel,
    pub patches: PatchFamilies,
    /// Read off the body before the fillets were cut in, where the
    /// original edges still are (§5.3 item #5).
    pub classification: VertexBlendClassification,
    pub cap_presolve: Option<&'a crate::construct::setback_cap_presolve::SetbackCapPresolveEntry>,
    pub corner: &'a super::blend_insert_setback_user::CornerRequest,
    pub orders: &'a CornerOrders,
}

/// The patch families a request enables over a cut corner.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct PatchFamilies {
    pub rational: bool,
    pub deg5: bool,
    pub biquintic_full: bool,
    pub biseptic: bool,
    pub two_stripe: bool,
    pub kp_binonic: bool,
    pub kp_polar: bool,
}

impl PatchFamilies {
    /// Whether one sub-patch family is asked for by name: the corners
    /// that are its reaching fixtures then keep the cut.
    pub(crate) fn names_a_sub_patch(self) -> bool {
        self.biquintic_full || self.biseptic || self.two_stripe || self.kp_binonic || self.kp_polar
    }
}

/// Close the corner of `build` with a smooth blend: the rungs of `climb`
/// after the direct apex. An output of no patches is a corner left
/// mitred.
///
/// # Errors
/// Why the corner cannot be read or cut, or that `budget` is spent.
pub(crate) fn insert_vertex_blend(
    brep: &mut BRep,
    build: &CornerBuild<'_>,
    climb: &mut Climb<CornerRung>,
    budget: &mut Budget,
) -> Result<InsertVertexBlendOutput, String> {
    let &CornerBuild {
        vertex,
        edge_indices,
        edge_geometries,
        tolerance,
        requested_continuity,
        classification,
        ..
    } = build;
    // PK-089: N >= 5 corners are all-or-nothing — an accepted PnS or
    // N-patch decomposition, or a full rollback to the mitred corner.
    // A lone undecomposed N-gon Gregory misrepresents the tiling and
    // shipped unmeasured; snapshot so partial routes can restore.
    let n5_entry_snapshot = (edge_indices.len() >= 5).then(|| brep.clone());

    // Repair the vertex's outgoing half-edge if it has become stale
    // due to prior topology operations (edge splitting, face splitting).
    repair_vertex_outgoing(brep, vertex)?;

    if edge_geometries.is_empty() {
        return Err(format!("vertex {vertex:?} has no fillet geometries"));
    }
    let face_info = collect_faces_around_vertex(brep, vertex)?;
    if face_info.is_empty() {
        return Err(format!("no faces found around vertex {vertex:?}"));
    }

    // §5.3 item #5 — `OppositeSide` flows through Gregory with a
    // saddle-specific central point. `Mixed` stays on polar-NURBS.
    let fillet_surfaces_pre = build_fillet_surface_list(edge_indices, edge_geometries);
    let radii_uniform_pre = corner_radii_uniform(edge_indices, edge_geometries, tolerance);
    let ball_owned = sphere_owns_corner(radii_uniform_pre, &fillet_surfaces_pre, classification);
    let setback_min_n = setback_min_n_for(
        edge_indices,
        edge_geometries,
        &fillet_surfaces_pre,
        classification,
        tolerance,
        build.patches.names_a_sub_patch(),
    );
    // The boundary ring opens a corner the caps reach and do not serve.
    let setback_declined =
        crate::construct::setback_vertex_topology::setback_topology_commit_enabled()
            && edge_indices.len() >= setback_min_n;
    let mut diagnostics = Vec::new();
    while let Some(rung) = climb.next_rung() {
        if let Err(spent) = budget.spend(CornerRung::LADDER) {
            climb.answered(spent);
            return Err(spent.to_string());
        }
        match rung {
            CornerRung::DirectApex => climb.skipped("tried before the corner was opened"),
            CornerRung::SetbackCaps => {
                let capped = blend_insert_setback_rung::setback_caps(
                    brep,
                    vertex,
                    edge_indices,
                    &fillet_surfaces_pre,
                    tolerance,
                    requested_continuity,
                    classification,
                    setback_min_n,
                    build.cap_presolve,
                    build.corner,
                    build.orders,
                    blend_insert_surface::corner_min_radius(edge_indices, edge_geometries),
                    budget,
                );
                match capped {
                    Ok(CapsOutcome::Served(output)) => {
                        climb.served();
                        return Ok(output);
                    }
                    Ok(CapsOutcome::Refused(why)) => {
                        climb.answered("the corner cap asked for is not available here");
                        return Ok((Vec::new(), None, why));
                    }
                    Ok(CapsOutcome::Declined {
                        reason,
                        diagnostics: why,
                    }) => {
                        climb.declined(reason);
                        diagnostics = why;
                    }
                    Ok(CapsOutcome::NotReached) => climb.skipped("the caps do not reach it"),
                    Err(e) => {
                        close_attempt(climb, budget, &e);
                        return Err(e);
                    }
                }
            }
            CornerRung::CutAndCover => {
                let covered = cut_and_cover(
                    brep,
                    build,
                    CutInputs {
                        entry: n5_entry_snapshot,
                        face_info: &face_info,
                        fillet_surfaces: &fillet_surfaces_pre,
                        radii_uniform: radii_uniform_pre,
                        ball_owned,
                        setback_declined,
                    },
                    diagnostics,
                    budget,
                );
                return match covered {
                    Ok(output) if output.0.is_empty() => {
                        climb.declined("no surface tiled the corner");
                        Ok(output)
                    }
                    Ok(output) => {
                        climb.served();
                        Ok(output)
                    }
                    Err(e) => {
                        close_attempt(climb, budget, &e);
                        Err(e)
                    }
                };
            }
            CornerRung::Mitre => climb.served(),
        }
    }
    Ok((Vec::new(), None, diagnostics))
}

/// What the cut takes from the corner as it was opened.
struct CutInputs<'a> {
    /// The body before the corner was touched, for a corner of five or
    /// more sides: it is tiled whole or left mitred (PK-089).
    entry: Option<BRep>,
    face_info: &'a [(FaceHandle, popkern_core::topology::HalfEdgeHandle)],
    fillet_surfaces: &'a [crate::fillet_surface::FilletSurfaceResult],
    radii_uniform: bool,
    ball_owned: bool,
    setback_declined: bool,
}

/// Cut the corner off and cover the cut.
///
/// For each face touching the vertex, splits off the corner triangle
/// with `mef()`, merges the triangles into one N-gon by removing edges
/// through the vertex with `kef()`, and gives the merged face the first
/// surface of `SurfaceRung` that is accepted.
fn cut_and_cover(
    brep: &mut BRep,
    build: &CornerBuild<'_>,
    cut: CutInputs<'_>,
    setback_diagnostics: Vec<ApexConstructionDiagnostic>,
    budget: &mut Budget,
) -> Result<InsertVertexBlendOutput, String> {
    let &CornerBuild {
        vertex,
        edge_indices,
        edge_geometries,
        tolerance,
        classification,
        ..
    } = build;
    let CutInputs {
        entry,
        face_info,
        fillet_surfaces: fillet_surfaces_pre,
        radii_uniform: radii_uniform_pre,
        ball_owned,
        setback_declined,
    } = cut;
    let local_indices_pre: Vec<usize> = (0..fillet_surfaces_pre.len()).collect();
    let n_sides = edge_indices.len();

    // Cap-kind dispatch: when the apex's incident fillets all share
    // a uniform radius within tolerance, suppress sphere-fit
    // substitution for this corner. The post-loop apex topology
    // rebuild then collapses the rolling-ball 6-vertex cap loop to a
    // 3-vertex cap-tangent-arc loop directly. For non-uniform
    // corners, substitution and rebuild stay active.
    let auto_disable_substitution = radii_uniform_pre;
    let saddle = matches!(classification, VertexBlendClassification::OppositeSide);
    let boundary_options = crate::blend::BlendBoundaryOptions {
        disable_sphere_fit_substitution: auto_disable_substitution.then_some(true),
        // PK-234: saddle bridges run through consumed support bands
        // without the rail-crossing station pushback (convex ring
        // corners get their pushed boundary inside the ring rung).
        ring_station_pushback: saddle,
        // The saddle N-quad cap builds in the saddle sense (PK-523).
        ring_sense: saddle.then_some(crate::blend::RingSenseRule::Saddle),
    };
    let rational_gregory_compatible = matches!(
        classification,
        VertexBlendClassification::SameSideConvex
            | VertexBlendClassification::SameSideConcave
            | VertexBlendClassification::OppositeSide,
    );
    // Compute the n-gon BlendBoundary whenever the rational-Gregory
    // dispatch or the PnS path could consume it — both share the
    // same boundary structure downstream.
    let mut n_gon_boundary: Option<BlendBoundary> = if n_sides >= 3 && rational_gregory_compatible {
        match blend::compute_blend_boundary_with_options(
            vertex,
            &local_indices_pre,
            fillet_surfaces_pre,
            brep,
            tolerance,
            boundary_options,
        ) {
            Ok(b) if b.segments.len() == 2 * n_sides => Some(b),
            _ => None,
        }
    } else {
        None
    };

    // Boundary-ring rung (PK-234 saddles, PK-239 convex extension) —
    // gate semantics, the convex pushed-boundary contract, and the
    // transactional carve live in `blend_insert_ring_rung`. On a
    // served ring `n_gon_boundary` is substituted with the carved
    // (pushed) boundary; on a decline dispatch below is bit-identical
    // to the mitred path.
    let sphere_claim_false =
        ball_owned && !cylinder_axes_mutually_orthogonal(edge_indices, edge_geometries);
    let (boundary_ring_eligible, ring_face, ring_decline) =
        blend_insert_ring_rung::boundary_ring_rung(
            brep,
            vertex,
            classification,
            build.patches.rational,
            setback_declined,
            sphere_claim_false,
            &mut n_gon_boundary,
            boundary_options,
            &local_indices_pre,
            fillet_surfaces_pre,
            n_sides,
            tolerance,
        );

    let blend_face = match ring_face {
        Some(face) => face,
        None => {
            // For each face, cut a chord between the face's two
            // fillet-trim-endpoint anchors. The V-containing sub-face is
            // the "corner region" (may be a triangle, quad, or pentagon
            // depending on how many intermediate cube-sub-split vertices
            // sit between V and the anchors).
            let _corner_faces =
                split_corner_triangles(brep, vertex, face_info, edge_geometries, tolerance)?;

            // Kef every V-edge separating two distinct faces;
            // last V-edge may become a same-face "bridge" handled by
            // the kev pass's `kev` after surface assignment.
            kef_cross_face_v_edges(brep, vertex)?
        }
    };

    // Compute the blend boundary + assign the surface. The
    // ring carve consumed the vertex (its region merge removed it),
    // so that path reuses the pre-carve boundary it was built from —
    // recomputation is impossible AND unnecessary (the ring IS the
    // boundary by construction).
    let fillet_surfaces = build_fillet_surface_list(edge_indices, edge_geometries);
    let local_indices: Vec<usize> = (0..fillet_surfaces.len()).collect();
    let blend_boundary = if ring_face.is_some() {
        n_gon_boundary
            .clone()
            .ok_or_else(|| "saddle ring path requires the n-gon boundary".to_string())?
    } else {
        blend::compute_blend_boundary_with_options(
            vertex,
            &local_indices,
            &fillet_surfaces,
            brep,
            tolerance,
            boundary_options,
        )
        .map_err(|e| format!("blend boundary computation failed: {e}"))?
    };
    let (method, achieved_continuity) = assign_blend_surface(
        brep,
        blend_face,
        &blend_boundary,
        &fillet_surfaces,
        classification,
        tolerance,
    )?;

    // Kev the remaining V-bridge if any. `kev` kills V
    // and the bridge edge simultaneously, un-pinching the merged
    // loop into a manifold polygon. This is R8 C6's crucial
    // topology fix — the old code left the bridge as an internal
    // dangling edge because its `kef` guard rejected same-loop
    // half-edge pairs. The saddle ring carve already consumed the
    // vertex in its region merge, so that path skips both steps.
    if ring_face.is_none() {
        kev_v_bridge(brep, vertex)?;
        remove_orphaned_vertex(brep, vertex);
    }

    // Sphere-fit substitution (N-path arm): when sphere-fit substitution
    // succeeded for `n_gon_boundary` and we're about to take the
    // simpler N-edge bridge construction (faces_2n=false — the
    // uniform-radius collapse case), write the substituted
    // boundary curves into blend_face's N outer-loop edges.
    // Without this, cube_uniform / pyramid_uniform never see the
    // substituted curves: the rational-Gregory branch below where
    // the previously-shipped 6c-D wiring lives is unreachable for
    // them.
    if let Some(boundary) = n_gon_boundary.as_ref()
        && boundary.sphere_fit_substituted
        && !face_has_2n_outer_half_edges(brep, blend_face, n_sides)
    {
        crate::construct::sphere_fit_edge_wire::wire_substituted_boundary_to_edges(
            brep,
            boundary,
            &[blend_face],
        );
    }

    // §5.3 item #6 — propagate pre-merge bridge-fallback names.
    let dispatch_boundary = n_gon_boundary.as_ref().unwrap_or(&blend_boundary);
    let bridge_fallbacks = dispatch_boundary.bridge_fallbacks.clone();
    let base_patch = CornerPatchInfo {
        vertex,
        n_sides: edge_indices.len(),
        method,
        achieved_continuity,
        classification,
        face: blend_face,
        bridge_fallbacks: bridge_fallbacks.clone(),
        overlap_remediated: false,
        relaxed_continuity_coplanarity: None,
        cap_sphere: None,
        sub_patch_provenance: None,
        setback_cap: false,
        exact_boundary_cap: false,
    };
    let mut diagnostics = setback_diagnostics;
    // The ring rung records its outcome either way — a decline means
    // the mitred fallback is serving (PK-236 deviation classes).
    diagnostics.extend(blend_insert_ring_rung::boundary_ring_diagnostic(
        boundary_ring_eligible,
        n_sides,
        ring_face,
        ring_decline.as_ref(),
    ));

    cover::cover(
        brep,
        build,
        cover::Cut {
            entry,
            blend_face,
            fillet_surfaces: fillet_surfaces_pre,
            ball_owned,
            compatible: rational_gregory_compatible,
            n_gon_boundary,
            blend_boundary,
            base_patch,
        },
        diagnostics,
        budget,
    )
}
