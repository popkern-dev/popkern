use popkern_math::hash::FastHashMap as HashMap;
use std::time::Duration;

use crate::time::Stopwatch;

use super::complex::PolyhedralSplineSurfaceComplex;
use super::complex_weld_report::{
    PolyhedralBoundaryWeldReport, PolyhedralBoundaryWeldTiming, PolyhedralWeldedSurfaceComplex,
};
use super::complex_weld_scope::{build_boundary_weld_scope, build_post_repair_weld_quality_scope};
use super::coverage::PolyhedralCoverageOptions;
use crate::geometry::Point3;
use crate::topology::{
    BRep, BrepCurveTrimReconstructionOptions, BrepDegenerateEdgeKind, BrepDegenerateEdgeOptions,
    BrepEdgeCurveCompletionDeclineReason, BrepEdgeCurveCompletionOptions,
    BrepEdgeCurveCompletionOutcome, BrepEdgeCurveCompletionReport,
    BrepEdgeSurfaceCompatibilityOptions, BrepExportQualityOptions, BrepFaceUseTrimAuthorityOptions,
    BrepRepairPipelineOptions, BrepSewingClassificationOptions, BrepSewingEdgePair,
    BrepSewingOptions, BrepSewingProvenance, BrepSnapSewingOptions, BrepTopologyOutputPolicy,
    BrepTrimRepairOptions, EdgeHandle, FaceSides, HalfEdgeHandle,
    analyze_brep_export_quality_with_local_diagnostics,
    analyze_scoped_brep_edge_surface_compatibility, analyze_scoped_brep_export_quality,
    analyze_scoped_brep_trims, build_brep_repair_action_artifact, edge_segment,
    repair_brep_boundary_edges_transactionally,
};

#[derive(Debug, Clone, Copy)]
struct BoundarySegment {
    component: usize,
    edge: EdgeHandle,
    start: Point3,
    end: Point3,
}

struct AssembledSurfaceComplex {
    brep: BRep,
    edge_component: HashMap<EdgeHandle, usize>,
}

pub fn weld_clean_surface_complex_boundaries(
    complex: &PolyhedralSplineSurfaceComplex,
    options: PolyhedralCoverageOptions,
) -> Result<PolyhedralWeldedSurfaceComplex, String> {
    let weld_clock = Stopwatch::start();
    let started_at = weld_clock.elapsed();
    let assembled = assemble_components(complex)?;
    let assembled_at = weld_clock.elapsed();
    let mut brep = assembled.brep;
    let mut edge_component = assembled.edge_component;
    // Seams where the components were refined differently: split so
    // both sides carry the same vertices before pairing by endpoints.
    let t_junction_splits = super::complex_weld_t_junction::split_boundary_t_junctions(
        &mut brep,
        &mut edge_component,
        options.c0_tolerance,
    )?;
    let brep = brep;
    let boundaries = brep_boundary_segments(&brep, &edge_component);
    let mut used = vec![false; boundaries.len()];
    let mut candidates = Vec::new();

    for a in 0..boundaries.len() {
        if used[a] {
            continue;
        }
        let mut best: Option<(usize, f64)> = None;
        for b in (a + 1)..boundaries.len() {
            if used[b] || boundaries[a].component == boundaries[b].component {
                continue;
            }
            let endpoint_gap = reversed_endpoint_gap(boundaries[a], boundaries[b]);
            if endpoint_gap > options.c0_tolerance {
                continue;
            }
            if best.is_none_or(|(_, current)| endpoint_gap < current) {
                best = Some((b, endpoint_gap));
            }
        }
        if let Some((b, gap)) = best {
            used[a] = true;
            used[b] = true;
            let _ = gap;
            candidates.push(BrepSewingEdgePair {
                first: boundaries[a].edge,
                second: boundaries[b].edge,
                provenance: BrepSewingProvenance {
                    first: format!("pns component {}", boundaries[a].component),
                    second: format!("pns component {}", boundaries[b].component),
                },
            });
        }
    }
    let scope = build_boundary_weld_scope(&brep, &candidates, &edge_component);
    let pre_repair_scoped_quality = analyze_scoped_brep_export_quality(
        &brep,
        &scope.export_quality_scope(),
        export_quality_options(options),
    );
    let candidates_at = weld_clock.elapsed();

    let result =
        repair_brep_boundary_edges_transactionally(&brep, &candidates, pipeline_options(options))
            .map_err(|failure| {
            format!(
                "post-weld repair failed at {:?}: {:?}",
                failure.stage, failure.reason
            )
        })?;
    let repaired_at = weld_clock.elapsed();
    let snap_report = result.report.snap_sewing.as_ref();
    let clean_report = snap_report.and_then(|report| report.clean_report.as_ref());
    let trim_repairs = result
        .report
        .trim_repair
        .as_ref()
        .map_or(0, |report| report.repaired_half_edges);
    let edge_curve_repairs = result
        .report
        .edge_curve_completion
        .as_ref()
        .map_or(0, |report| report.completed_edges);
    let edge_curve_declines = result
        .report
        .edge_curve_completion
        .as_ref()
        .map_or(0, |report| report.declined_edges);
    let edge_curve_decline_reasons = result
        .report
        .edge_curve_completion
        .as_ref()
        .map_or_else(Vec::new, edge_curve_decline_reasons);
    let degenerate_report = result.report.degenerate_edges.as_ref();
    let degenerate_edges = degenerate_report.map_or(0, |report| report.degenerate_edges);
    let collapsed_surface_trims =
        degenerate_report.map_or(0, |report| report.collapsed_surface_trims);
    let zero_length_vertex_edges =
        degenerate_report.map_or(0, |report| report.zero_length_vertex_edges);
    let ambiguous_degenerate_edges = degenerate_report.map_or(0, |report| {
        report
            .findings
            .iter()
            .filter(|finding| finding.kind == BrepDegenerateEdgeKind::AmbiguousCollapsedTrim)
            .count()
    });
    let topology_errors = result.report.loop_shell.as_ref().map_or(0, |report| {
        report
            .findings
            .iter()
            .filter(|finding| {
                finding.severity == crate::topology::BrepTopologyDiagnosticSeverity::Error
            })
            .count()
    });
    let topology_warnings = result.report.loop_shell.as_ref().map_or(0, |report| {
        report
            .findings
            .iter()
            .filter(|finding| {
                finding.severity == crate::topology::BrepTopologyDiagnosticSeverity::Warning
            })
            .count()
    });
    let post_repair_scope =
        build_post_repair_weld_quality_scope(&result.brep, &candidates, &result.report);
    let post_repair_scoped_quality = analyze_scoped_brep_export_quality(
        &result.brep,
        &post_repair_scope,
        export_quality_options(options),
    );
    let scoped_trims = analyze_scoped_brep_trims(
        &result.brep,
        &post_repair_scope.half_edges,
        trim_options(options),
    );
    let scoped_edge_surfaces = analyze_scoped_brep_edge_surface_compatibility(
        &result.brep,
        &post_repair_scope.half_edges,
        pipeline_options(options).edge_surface_compatibility,
    );
    let export_quality = analyze_brep_export_quality_with_local_diagnostics(
        &result.brep,
        export_quality_options(options),
        scoped_trims,
        (
            post_repair_scoped_quality.pcurve_blockers,
            post_repair_scoped_quality.max_pcurve_deviation,
        ),
        (
            scoped_edge_surfaces.incompatible_half_edges,
            scoped_edge_surfaces.max_deviation,
        ),
    );
    let quality_at = weld_clock.elapsed();
    let export_blockers = export_quality.topology_blockers
        + export_quality.trim_blockers
        + export_quality.edge_curve_blockers
        + export_quality.pcurve_blockers
        + usize::from(!export_quality.validation_passed);
    let repair_actions = build_brep_repair_action_artifact(&result.report.actions);
    let actions_at = weld_clock.elapsed();
    let report = PolyhedralBoundaryWeldReport {
        candidate_pairs: result.report.candidate_pairs,
        welded_pairs: clean_report.map_or(0, |report| report.accepted_pairs),
        declined_pairs: snap_report.map_or(0, |report| {
            report.declined_pairs.len()
                + report
                    .clean_report
                    .as_ref()
                    .map_or(0, |clean| clean.declined_pairs.len())
        }),
        remaining_boundary_edges: result.brep.free_edges().len(),
        t_junction_splits,
        max_weld_gap: clean_report.map_or(0.0, |report| {
            report.max_endpoint_gap.max(report.max_surface_gap)
        }),
        trim_repairs,
        edge_curve_repairs,
        edge_curve_declines,
        edge_curve_decline_reasons,
        classification_buckets: result.report.classification.as_ref().map_or_else(
            Vec::new,
            |report| {
                report
                    .buckets
                    .iter()
                    .map(|bucket| (bucket.bucket, bucket.count))
                    .collect()
            },
        ),
        degenerate_edges,
        collapsed_surface_trims,
        zero_length_vertex_edges,
        ambiguous_degenerate_edges,
        topology_errors,
        topology_warnings,
        export_ready: export_quality.is_ready(),
        expected_open_sheet_boundaries: export_quality.boundary_edges > 0
            && export_quality.topology_blockers == 0,
        export_blockers,
        missing_edge_curves: export_quality.missing_edge_curves,
        trim_blockers: export_quality.trim_blockers,
        scope,
        pre_repair_scoped_quality,
        post_repair_scoped_quality,
        timing: PolyhedralBoundaryWeldTiming {
            assemble_ms: span_ms(started_at, assembled_at),
            candidate_match_ms: span_ms(assembled_at, candidates_at),
            repair_pipeline_ms: span_ms(candidates_at, repaired_at),
            export_quality_ms: span_ms(repaired_at, quality_at),
            repair_artifact_ms: span_ms(quality_at, actions_at),
            total_ms: span_ms(started_at, actions_at),
        },
    };
    // The assembly gives every face a solid region behind it; a surface
    // the weld leaves open (free edges) is a sheet, its faces void on
    // both sides. Unsettled it read General (the welded PnS cylinder,
    // 120 free edges, every vertex of one use, PK-1171), which every
    // kind gate turns away.
    let mut brep = result.brep;
    brep.settle_open_shells();
    Ok(PolyhedralWeldedSurfaceComplex {
        brep,
        report,
        repair_actions,
    })
}

/// Milliseconds between two same-stopwatch checkpoints; `None` when
/// the platform clock is unavailable (clockless wasm32 browser
/// target) so timing is honestly absent rather than zero.
fn span_ms(earlier: Option<Duration>, later: Option<Duration>) -> Option<u128> {
    Some(later?.saturating_sub(earlier?).as_millis())
}

fn pipeline_options(options: PolyhedralCoverageOptions) -> BrepRepairPipelineOptions {
    let clean_sewing = BrepSewingOptions {
        tolerance: options.c0_tolerance,
        samples: options.samples,
        require_surface_agreement: true,
        validate_output: true,
        allow_nonmanifold_edges: false,
    };
    BrepRepairPipelineOptions {
        classification: BrepSewingClassificationOptions {
            exact_tolerance: options.c0_tolerance,
            snap_tolerance: options.c0_tolerance,
            samples: options.samples,
            require_surface_agreement: true,
            allow_nonmanifold_edges: false,
        },
        snap_sewing: BrepSnapSewingOptions {
            max_vertex_motion: 0.0,
            clean_sewing,
        },
        trim_repair: trim_options(options),
        edge_curve_completion: BrepEdgeCurveCompletionOptions {
            tolerance: options.c0_tolerance,
            samples: options.samples,
            allow_vertex_segments_without_surface: true,
            require_all_completed: false,
            validate_output: true,
        },
        curve_trim_reconstruction: BrepCurveTrimReconstructionOptions {
            tolerance: options.c0_tolerance,
            samples: options.samples,
            replace_existing: false,
            replace_stale_existing: true,
            expand_bounded_surface_domains: true,
            require_all_reconstructed: false,
            validate_output: true,
        },
        edge_surface_compatibility: BrepEdgeSurfaceCompatibilityOptions {
            tolerance: options.c0_tolerance,
            max_anchor_motion: 0.0,
            samples: options.samples,
            require_all_compatible: false,
            validate_output: true,
        },
        face_use_trim_authority: BrepFaceUseTrimAuthorityOptions {
            tolerance: options.c0_tolerance,
            samples: options.samples,
        },
        degenerate_edges: BrepDegenerateEdgeOptions {
            tolerance: options.c0_tolerance,
            samples: options.samples,
        },
        require_all_pairs_repaired: true,
        complete_edge_curves: true,
        reconstruct_curve_trims: false,
        repair_edge_surfaces: false,
        repair_face_use_trim_authority: false,
        repair_trims: false,
        diagnose_loop_shell: true,
        topology_output: BrepTopologyOutputPolicy::OpenSheet,
    }
}

fn trim_options(options: PolyhedralCoverageOptions) -> BrepTrimRepairOptions {
    BrepTrimRepairOptions {
        endpoint_tolerance: options.c0_tolerance,
        sampled_tolerance: options.c0_tolerance,
        samples: options.samples,
        validate_output: true,
    }
}

fn export_quality_options(options: PolyhedralCoverageOptions) -> BrepExportQualityOptions {
    BrepExportQualityOptions {
        topology_output: BrepTopologyOutputPolicy::OpenSheet,
        trim: trim_options(options),
        require_edge_curves: true,
        allow_collapsed_trim_edge_curves: true,
        max_pcurve_deviation: Some(options.c0_tolerance),
        max_edge_surface_deviation: Some(options.c0_tolerance),
        validate_brep: true,
    }
}

fn edge_curve_decline_reasons(
    report: &BrepEdgeCurveCompletionReport,
) -> Vec<(BrepEdgeCurveCompletionDeclineReason, usize)> {
    let mut counts = Vec::<(BrepEdgeCurveCompletionDeclineReason, usize)>::new();
    for decision in &report.decisions {
        let BrepEdgeCurveCompletionOutcome::Declined(reason) = decision.outcome else {
            continue;
        };
        if let Some((_, count)) = counts.iter_mut().find(|(kind, _)| *kind == reason) {
            *count += 1;
        } else {
            counts.push((reason, 1));
        }
    }
    counts
}

fn assemble_components(
    complex: &PolyhedralSplineSurfaceComplex,
) -> Result<AssembledSurfaceComplex, String> {
    let mut out = BRep::new(crate::tolerance::Tolerance::default());
    let mut edge_component = HashMap::default();
    let (_solid, shell) = out.add_solid_region(Default::default());
    for (component_index, component) in complex.components.iter().enumerate() {
        copy_component_brep(
            &mut out,
            shell,
            component_index,
            &component.brep,
            &mut edge_component,
        )?;
    }
    Ok(AssembledSurfaceComplex {
        brep: out,
        edge_component,
    })
}

fn copy_component_brep(
    out: &mut BRep,
    sides: FaceSides,
    component_index: usize,
    src: &BRep,
    edge_component: &mut HashMap<EdgeHandle, usize>,
) -> Result<(), String> {
    let mut vertices = HashMap::default();
    let mut edges = HashMap::default();
    let mut half_edges = HashMap::default();
    let mut loops = HashMap::default();
    let mut faces = HashMap::default();

    for (old, vertex) in &src.vertices {
        vertices.insert(old, out.vertices.insert(vertex.clone()));
    }
    for (old, edge) in &src.edges {
        let new = out.insert_edge_tracked(edge.clone());
        edges.insert(old, new);
        edge_component.insert(new, component_index);
        if src.is_free_edge(old) {}
    }
    for (old, half_edge) in &src.half_edges {
        half_edges.insert(old, out.half_edges.insert(half_edge.clone()));
    }
    for (old, loop_) in &src.loops {
        loops.insert(old, out.loops.insert(loop_.clone()));
    }
    for (old, face) in &src.faces {
        let mut new_face = face.clone();
        new_face.back = sides.back;
        new_face.front = sides.front;
        let new = out.faces.insert(new_face);
        out.anchor_unset_sides(new);
        faces.insert(old, new);
    }

    for (old, edge) in &src.edges {
        out.edges[edges[&old]].half_edge = half_edges[&edge.half_edge];
    }
    // Each vertex's outgoing half-edge, through the same map: copied as
    // it stood, it named a half-edge of the source body (PK-1443).
    for (old, vertex) in &src.vertices {
        if let Some(&outgoing) = half_edges.get(&vertex.outgoing) {
            out.vertices[vertices[&old]].outgoing = outgoing;
        }
    }
    for (old, half_edge) in &src.half_edges {
        let new = half_edges[&old];
        out.set_fin_origin(new, vertices[&half_edge.origin]);
        match half_edge.mate() {
            Some(mate) => out.half_edges[new].set_mate(remap_half_edge(mate, &half_edges)),
            None => out.half_edges[new].clear_mate(),
        }
        out.half_edges[new].next = half_edges[&half_edge.next];
        out.half_edges[new].prev = half_edges[&half_edge.prev];
        out.half_edges[new].edge = edges[&half_edge.edge];
        out.half_edges[new].loop_ = loops[&half_edge.loop_];
    }
    for (old, loop_) in &src.loops {
        let new = loops[&old];
        out.loops[new].half_edge = half_edges[&loop_.half_edge];
        out.loops[new].face = faces[&loop_.face];
    }
    for (old, face) in &src.faces {
        let new = faces[&old];
        out.faces[new].outer_loop = loops[&face.outer_loop];
        out.faces[new].inner_loops = face.inner_loops.iter().map(|loop_| loops[loop_]).collect();
    }
    Ok(())
}

fn remap_half_edge(
    old: HalfEdgeHandle,
    half_edges: &HashMap<HalfEdgeHandle, HalfEdgeHandle>,
) -> HalfEdgeHandle {
    half_edges.get(&old).copied().unwrap_or_default()
}

fn brep_boundary_segments(
    brep: &BRep,
    edge_component: &HashMap<EdgeHandle, usize>,
) -> Vec<BoundarySegment> {
    brep.free_edges()
        .into_iter()
        .filter_map(|edge| {
            edge_segment(brep, edge).map(|(start, end)| BoundarySegment {
                component: edge_component.get(&edge).copied().unwrap_or_default(),
                edge,
                start,
                end,
            })
        })
        .collect()
}

fn reversed_endpoint_gap(a: BoundarySegment, b: BoundarySegment) -> f64 {
    a.start.distance_to(&b.end).max(a.end.distance_to(&b.start))
}

#[cfg(test)]
#[path = "complex_weld_tests.rs"]
mod tests;
