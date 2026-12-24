//! The construct-stage driver: apply computed fillet/chamfer
//! geometry to a BRep (anchor splits, face-trim splits, consumed
//! merges, surface assignment, vertex blends).

use super::*;
use crate::error::{BlendFailure, BlendWarning};
use crate::types::VertexMode;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, VertexHandle};

/// Apply computed fillet/chamfer geometry to a BRep. 3-phase: A perp splits, B multi-chord face splits, C kef merge + surface assign. `excluded_direct_apex_vertices` = PK-250 retry exclusions. `cancel` = §17 cooperative cancellation, polled between stages and corners. `corner_reporter` = per-corner progress inside the dominant vertex-blend loop (PK-276).
#[allow(clippy::too_many_arguments)]
pub fn apply_blend_geometry(
    brep: &BRep,
    edge_geometries: &[EdgeGeometry],
    tolerance: &Tolerance,
    vertex_mode: &VertexMode,
    use_rational_gregory: bool,
    use_deg5_gregory: bool,
    use_biquintic_full_gregory: bool,
    use_biseptic_gregory: bool,
    use_two_stripe_gregory: bool,
    use_kp_binonic_gregory: bool,
    use_kp_polar_gregory: bool,
    use_direct_apex_construction: bool,
    requested_continuity: crate::types::ContinuityLevel,
    excluded_direct_apex_vertices: &std::collections::BTreeSet<VertexHandle>,
    corner_cap: crate::types::CornerCapPreference,
    corner_setback: &crate::types::CornerSetback,
    cancel: Option<&crate::cancellation::CancellationToken>,
    // `+ '_` keeps the trait object's pointee lifetime independent of
    // the reborrow so callers can reuse their reporter after this call.
    mut reporter: Option<&mut (dyn crate::progress::ProgressReporter + '_)>,
) -> Result<ApplyBlendResult, ApplyBlendError> {
    let mut result = brep.clone();
    post_pipeline::determinism_trace_mod::pre_apply_trace(brep, edge_geometries);
    let mut failures: Vec<(EdgeHandle, BlendFailure)> = Vec::new();
    let mut warnings: Vec<(EdgeHandle, BlendWarning)> = Vec::new();
    let mut corner_patches: Vec<crate::types::CornerPatchInfo> = Vec::new();
    let mut repair_report = crate::types::BlendRepairReport::default();
    let mut unresolved_corners: Vec<corner_resolution::UnresolvedCorner> = Vec::new();
    let mut late_wire_jobs: corner_climb::BoundaryFaceJobs = Vec::new();
    let mut support_seam_jobs: corner_climb::BoundaryFaceJobs = Vec::new();
    // §6c-direct-apex dispatch.d — faces authored by `try_direct_apex_construction`,
    // protected so sliver_absorb/cap_insert/late re-wiring don't re-author the cap.
    let mut direct_apex_built_faces: Vec<popkern_core::topology::FaceHandle> = Vec::new();
    let mut pipeline_timing = pipeline_timing::ApplyBlendPipelineTiming::default();
    // A sub-patch family flag keeps the vertex-blend ladder reachable on
    // the corners that are its reaching fixtures: direct-apex promotion
    // stands down for it, and so does the setback rung's oblique-corner
    // eligibility (PK-597).
    let patches = blend_insert::PatchFamilies {
        rational: use_rational_gregory,
        deg5: use_deg5_gregory,
        biquintic_full: use_biquintic_full_gregory,
        biseptic: use_biseptic_gregory,
        two_stripe: use_two_stripe_gregory,
        kp_binonic: use_kp_binonic_gregory,
        kp_polar: use_kp_polar_gregory,
    };
    let explicit_subpatch_family = patches.names_a_sub_patch();
    // PK-603: a stated setback/fitted preference keeps direct apex off
    // the corners its rung can reach, so the rung runs there first.
    let excluded_direct_apex_vertices: &std::collections::BTreeSet<VertexHandle> =
        &excluded_direct_apex_vertices
            .union(&corner_cap_preference::rung_claimed_corners(
                brep,
                vertex_mode,
                edge_geometries,
                (corner_cap, corner_setback),
                tolerance,
                explicit_subpatch_family,
            ))
            .copied()
            .collect();
    // PK-127: promotion decided pre-Phase-A; anchors + dispatch share it.
    let mut promoted_apexes = direct_apex_promotion::promoted_apexes_for_mode(
        brep,
        vertex_mode,
        edge_geometries,
        direct_apex_promotion::PromotionFlags {
            use_rational_gregory,
            use_kp_binonic_gregory,
            explicit_subpatch_family_requested: explicit_subpatch_family,
        },
        tolerance,
    );
    promoted_apexes.retain(|vertex| !excluded_direct_apex_vertices.contains(vertex));
    let (mut split_state, ms) = pipeline_timing::timed(|| {
        perpendicular_splits::run_perpendicular_splits(
            brep,
            &mut result,
            edge_geometries,
            tolerance,
            perpendicular_splits::DirectApexRouting {
                global: use_direct_apex_construction,
                promoted: &promoted_apexes,
                excluded: excluded_direct_apex_vertices,
            },
            &mut failures,
        )
    });
    pipeline_timing.perpendicular_split_ms = ms;
    direct_apex_built_faces.extend(split_state.whole_strips.protected());
    post_pipeline::determinism_trace("post_perp_splits", &result);
    let (trim_outcome, ms) = pipeline_timing::timed(|| {
        face_trim_pipeline::apply_face_trim_pipeline(
            brep,
            &mut result,
            edge_geometries,
            tolerance,
            &split_state.perp_data,
            &mut split_state.descendants,
            &mut failures,
        )
    });
    let trimmed = trim_outcome.fillet_faces.iter().map(|(&i, &f)| (i, f));
    let strips = crate::blend_origins::Strips::of(
        brep,
        edge_geometries,
        trimmed.chain(split_state.whole_strips.strips()),
    );
    strips.state(&mut result);
    repair_report.region_resolved_trims = trim_outcome.region_or_curved_trims;
    pipeline_timing.face_trim_ms = ms;
    post_pipeline::determinism_trace("post_face_trim", &result);

    // Hole-rim terminal discs (PK-185/186) join the protected set.
    direct_apex_built_faces.extend(hole_rim_terminal_disc::author_reflex_end_discs(
        &mut result,
        edge_geometries,
        &split_state.perp_data,
        &trim_outcome.fillet_faces,
        tolerance,
        &mut failures,
    ));
    post_pipeline::determinism_trace("post_reflex_discs", &result);
    // Transactional: ANY apply-phase failure fails the whole
    // operation. The prior all-failed-only gate let partial applies
    // proceed with the failures silently discarded — measured: a
    // 6-spec seam-crossing chain returned Ok with ONE torus band and
    // five blends missing, body validating clean (the same silent
    // wrong-shape class the Phase-2 gate closed one layer up).
    if !failures.is_empty() {
        return Err(ApplyBlendError::Failures(failures));
    }
    apply_cancel_poll(cancel)?; // §17 stage-boundary poll (post-trim).

    // Vertex blend handling. `BTreeMap` keyed on VertexHandle for
    // deterministic insertion order across runs. The closure reports what
    // stopped it, if anything (the early return happens outside the timing
    // wrapper).
    let (stopped, ms) = pipeline_timing::timed(|| {
        if *vertex_mode == VertexMode::Mitred {
            unresolved_corners.extend(corner_resolution::requested_mitre_corners(
                &result,
                edge_geometries,
            ));
        }
        if *vertex_mode == VertexMode::Smooth && edge_geometries.len() > 1 {
            // Closed edges count ONCE at their closure vertex — a
            // closure vertex is not a corner and must not enter the
            // vertex-blend dispatch as one (PK-296).
            let mut vertex_edges = crate::analysis::vertex_incidences(
                edge_geometries
                    .iter()
                    .map(|eg| (eg.analysis.vertex_start, eg.analysis.vertex_end)),
            );
            // Tangent-chain junctions are continuations, not corners
            // (PK-733): their strips meet on the junction section,
            // which `junction_section_settle` authors after the corners.
            let junctions = super::g1_junction::junction_vertices(
                brep,
                edge_geometries.iter().map(|eg| {
                    (
                        eg.analysis.edge,
                        eg.analysis.vertex_start,
                        eg.analysis.vertex_end,
                    )
                }),
            );
            vertex_edges.retain(|v, _| !junctions.contains(v));
            // Reflex pair mitres likewise: the seam pass settles them.
            let mitres = split_state.junction_corners();
            vertex_edges.retain(|v, _| !mitres.contains(v));
            // §5.3 item #5 — classify on the ORIGINAL `brep` (pre-Phase
            // A-through-C). Post-modification, original edge handles are
            // stale and `classify_vertex_blend` silently defaults to
            // `SameSideConvex`, masking `OppositeSide` saddles.
            type VC = crate::vertex_classifier::VertexBlendClassification;
            let precomputed: std::collections::BTreeMap<VertexHandle, VC> = vertex_edges
                .iter()
                .map(|(v, eis)| {
                    let edges: Vec<_> = eis
                        .iter()
                        .filter_map(|&i| edge_geometries.get(i).map(|g| g.analysis.edge))
                        .collect();
                    let c = crate::vertex_classifier::classify_vertex_blend(
                        brep, *v, &edges, tolerance,
                    )
                    .classification;
                    (*v, c)
                })
                .collect();
            // PK-278 parallel solve phase (contract: presolve module docs).
            let cap_presolve = setback_cap_presolve::presolve_setback_caps(
                &result,
                &vertex_edges,
                edge_geometries,
                &precomputed,
                tolerance,
                explicit_subpatch_family,
                apply_cancel_poll(cancel).is_err(),
            );
            // PK-276 per-corner progress: corners are the dominant
            // apply cost, so each completed corner ticks the reporter.
            let total_corners = vertex_edges
                .values()
                .filter(|edge_indices| edge_indices.len() >= 2)
                .count();
            let mut corner_index = 0usize;
            for (vertex, edge_indices) in &vertex_edges {
                // §17 per-corner poll: corner construction dominates apply
                // wall-clock — bounds a cancelled run's stretch to one corner.
                if apply_cancel_poll(cancel).is_err() {
                    return Some(ApplyBlendError::Cancelled);
                }
                if edge_indices.len() >= 2 {
                    let corner_started = popkern_core::time::Stopwatch::start();
                    let pre = precomputed.get(vertex).copied().unwrap_or(
                        crate::vertex_classifier::VertexBlendClassification::SameSideConvex,
                    );
                    let closed = corner_climb::close_corner(
                        &corner_climb::Corner {
                            input: brep,
                            vertex: *vertex,
                            edge_indices,
                            edge_geometries,
                            tolerance,
                            requested_continuity,
                            patches,
                            classification: pre,
                            cap_presolve: cap_presolve.get(vertex),
                            corner_cap,
                            corner_setback,
                            // PK-258: the serving-retry exclusion binds the
                            // per-apex flag directly: pruning promotion alone
                            // is a no-op when the global flag is on (measured:
                            // byte-identical rerun).
                            direct_apex: !excluded_direct_apex_vertices.contains(vertex)
                                && (use_direct_apex_construction
                                    || promoted_apexes.contains(vertex)),
                            use_direct_apex_construction,
                            descendants: &split_state.descendants,
                        },
                        &mut result,
                        &mut corner_climb::CornerSinks {
                            failures: &mut failures,
                            warnings: &mut warnings,
                            corner_patches: &mut corner_patches,
                            repair_report: &mut repair_report,
                            unresolved_corners: &mut unresolved_corners,
                            late_wire_jobs: &mut late_wire_jobs,
                            support_seam_jobs: &mut support_seam_jobs,
                            direct_apex_built_faces: &mut direct_apex_built_faces,
                        },
                    );
                    // Every face the corner made is there for the corner.
                    let cause = crate::blend_origins::corner_cause(
                        brep,
                        *vertex,
                        edge_indices
                            .iter()
                            .map(|&i| edge_geometries[i].analysis.edge),
                    );
                    result.rest_made_from(&cause);
                    if let Err(spent) = closed {
                        return Some(ApplyBlendError::Exhausted(spent));
                    }
                    // Corner done (served, fell back, or mitred).
                    apply_types::emit_corner_progress(
                        &mut reporter,
                        *vertex,
                        &mut corner_index,
                        total_corners,
                        corner_started,
                    );
                }
                post_pipeline::determinism_trace(&format!("post_vertex_{vertex:?}"), &result);
            }
        }
        None
    });
    pipeline_timing.vertex_blend_ms = ms;
    if let Some(stopped) = stopped {
        return Err(stopped);
    }
    // A strict corner-cap decline fails the operation (transactional).
    if !failures.is_empty() {
        return Err(ApplyBlendError::Failures(failures));
    }
    // Fillet end runoff: trim strips at planar end faces they
    // overshoot and cut the end faces' sharp corners back to the
    // runoff curve (see end_runoff module docs).
    let setback_blend_present = corner_patches.iter().any(|cp| cp.setback_cap);
    end_runoff_report::apply_and_report(&mut result, setback_blend_present, &mut repair_report);
    post_pipeline::determinism_trace("post_vertex_blend", &result);
    post_pipeline::determinism_face_trace("post_vertex_blend", &result);
    let (_, ms) = pipeline_timing::timed(|| {
        post_pipeline::determinism_trace("pre_post_pipeline", &result);
        let setback_blend_present = corner_patches.iter().any(|cp| cp.setback_cap);
        post_pipeline::run_post_blend_pipeline(post_pipeline::PostBlendPipelineInputs {
            source_brep: brep,
            setback_blend_present,
            result: &mut result,
            edge_geometries,
            tolerance,
            late_wire_jobs: &late_wire_jobs,
            support_seam_jobs: &support_seam_jobs,
            direct_apex_built_faces: &direct_apex_built_faces,
            warnings: &mut warnings,
            corner_patches: &mut corner_patches,
            repair_report: &mut repair_report,
        })
    });
    pipeline_timing.post_pipeline_ms = ms;
    // A strip a later stage merged a trimmed-off scrap into is still the
    // strip.
    strips.state(&mut result);
    crate::blend_origins::state_corners(&mut result, brep, edge_geometries, &corner_patches);
    crate::blend_origins::state_repaired(&mut result, brep, edge_geometries);
    repair_report
        .apex_diagnostics
        .push(pipeline_timing.diagnostic(
            edge_geometries.len(),
            corner_patches.len(),
            warnings.len(),
            direct_apex_built_faces.len(),
            late_wire_jobs.len(),
            support_seam_jobs.len(),
        ));
    Ok(ApplyBlendResult {
        brep: result,
        warnings,
        corner_patches,
        repair_report,
        unresolved_corners,
    })
}
