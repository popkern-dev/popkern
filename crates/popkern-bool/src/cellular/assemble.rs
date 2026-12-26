//! Order-independent BRep assembly from selected graph fragments.
//!
//! Unlike `merge/assemble.rs`, this assembly pre-creates all edges from
//! a canonical set (sorted by node indices) before wiring loops. This
//! makes the output independent of fragment iteration order, enabling
//! BVH-based face-pair filtering.

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::{
    constructors::builder::BRepBuilder,
    tolerance::Tolerance,
    topology::{BRep, HalfEdgeHandle, VertexHandle},
};

use super::assemble_cleanup::cleanup_unwired;
use crate::error::{BoolDiagnostics, BoolError, Stage};
use crate::merge::fragment_classify::FragmentSelection;
use crate::merge::graph::{EdgeSource, IntersectionGraph, Operand};
use crate::merge::walk::Fragment;

/// Assemble a BRep from selected fragments using order-independent edge creation.
///
/// 1. Collect all vertices needed by kept fragments
/// 2. Collect all unique edges (canonical: min_node, max_node)
/// 3. Create all vertices and edges upfront
/// 4. Wire fragment loops using the pre-created edges
/// 5. Attach surface geometry
/// `carried` receives result edges built from UNSPLIT original edges.
#[path = "assemble_material_audit.rs"]
mod assemble_material_audit;

#[allow(clippy::too_many_arguments)]
pub(crate) fn cellular_assemble(
    graph: &IntersectionGraph,
    fragments: &[Fragment],
    selections: &[FragmentSelection],
    operands: &[&BRep],
    tolerance: Tolerance,
    carried: &mut crate::serve_region::Carried,
    far: super::assemble_far_carry::FarCarry<'_>,
    split: Option<&crate::complex::split_plan::SplitPlan>,
) -> Result<BRep, BoolDiagnostics> {
    let mut carry = super::assemble_far_carry::Carry::new(far);
    let mut builder = BRepBuilder::new();
    super::assemble_edge_geometry::carry_imprecision_ceiling(builder.brep_mut(), operands);
    let solid = builder.add_solid();
    let shell = builder.add_shell(solid);
    let origins = super::assemble_origins::GraphOrigins::new(graph, fragments, operands);

    // Step 1: Collect all nodes needed by kept fragments.
    let kept: Vec<usize> = (0..fragments.len())
        .filter(|&i| selections[i].keep)
        .collect();

    let needed_nodes =
        super::assemble_cleanup::nodes_of(graph, kept.iter().map(|&f| &fragments[f]));

    // Step 2: Create vertices (sorted by node index for determinism).
    let mut node_to_vertex: HashMap<usize, VertexHandle> = HashMap::default();
    for &node in &needed_nodes {
        let vh = builder.add_vertex(graph.nodes[node].position);
        node_to_vertex.insert(node, vh);
        carry.vertex(&graph.nodes[node].source, vh);
        origins.vertex(&mut builder, node, vh);
    }

    // Step 3: Collect all unique edges. CANONICAL KEY = the graph
    // edge's own identity, min(he, twin) — NOT the node pair: two
    // distinct edges can connect the same nodes (the two arcs of a
    // split intersection circle) and a closed intersection curve is
    // a self-loop whose node pair (n, n) cannot distinguish it from
    // anything else at that node. Node-pair keying merged those,
    // dropping curves and mispairing faces.
    let mut canonical_edges: std::collections::BTreeMap<usize, usize> =
        std::collections::BTreeMap::new();

    for &fi in &kept {
        let sel = &selections[fi];
        let frag = &fragments[fi];
        for &raw_ghe in frag
            .outer_loop
            .iter()
            .chain(frag.inner_loops.iter().flat_map(|l| l.iter()))
        {
            let ghe = if sel.flip {
                graph.half_edges[raw_ghe].twin
            } else {
                raw_ghe
            };
            let twin = graph.half_edges[ghe].twin;
            let key = ghe.min(twin);
            canonical_edges.entry(key).or_insert(key);
        }
    }

    // Step 4: Create all edges upfront (deterministic order from
    // BTreeMap). Map: min-half-edge → (he_fwd, he_twin) where fwd
    // follows the MIN graph half-edge's direction.
    let mut edge_he_map: HashMap<usize, (HalfEdgeHandle, HalfEdgeHandle)> = HashMap::default();

    // DEGENERATE edges — coincident endpoint nodes with no curve on
    // either half (a genuine closed rim carries its circle) — are
    // boolean residue at discarded tool corners. Creating them left
    // zero-length curveless edges in the output (χ' drifted to 1 and
    // the mesher choked); skip creation and splice them out of the
    // fragment loops below.
    let is_degenerate_key = |key| super::assemble_edge_geometry::is_degenerate_key(graph, key);
    // COINCIDENT-PAIR UNIFICATION: a boundary edge piece and a record
    // spanning the SAME points with the SAME geometry share ONE brep
    // edge (creating both left a non-manifold seam along a flush
    // gusset's wall line); the loop wiring then consumes complementary
    // directions. Judged at the tolerance: `assemble_span_unify.rs`.
    let mut spans = super::assemble_span_unify::SpanRegistry::new(
        tolerance.linear() * 10.0,
        tolerance.linear_reach(),
    );
    // The graph edges each built edge stands for, by the first.
    let mut built_from: HashMap<usize, Vec<usize>> = HashMap::default();
    let span_points = |key: usize| super::assemble_edge_geometry::span_sample_points(graph, key);
    for (&key, &sample_ghe) in &canonical_edges {
        if is_degenerate_key(key) {
            continue;
        }
        let (nodes, pa, pb, mid) = span_points(key);
        if let Some(prior_key) = spans.prior_for(graph, operands, key, (nodes, pa, pb, mid)) {
            // Align directions: the two graph pairs may run opposite
            // ways along the same span. Handing both sides the same
            // forward half-edge produced direction conflicts and the
            // resolver minted duplicates — undoing the unification.
            let prior_pair = edge_he_map[&prior_key];
            // Compared by POSITIONS, not node indices: the unified pairs
            // may reference near-coincident but distinct nodes.
            let same_dir = super::assemble_span_unify::runs_same_way(
                graph,
                key,
                prior_key,
                tolerance.linear() * 10.0,
            );
            let pair = if same_dir {
                prior_pair
            } else {
                (prior_pair.1, prior_pair.0)
            };
            edge_he_map.insert(key, pair);
            let same = built_from.entry(prior_key).or_default();
            same.push(key);
            let edge = builder.brep().half_edges[pair.0].edge;
            origins.edge(&mut builder, same, edge);
            if popkern_core::trace::trace_enabled("boolean") {
                eprintln!(
                    "  [assemble] edge key {key}: UNIFIED with key {prior_key} (same_dir={same_dir})"
                );
            }
            continue;
        }
        spans.register(nodes, pa, pb, mid, key);
        let (na, nb) = nodes;
        let vh_a = node_to_vertex[&na];
        let vh_b = node_to_vertex[&nb];
        let (edge_h, he_fwd, he_twin) = builder.add_edge(vh_a, vh_b);
        carry.edge(&graph.half_edges[key].source, edge_h, carried);
        built_from.insert(key, vec![key]);
        origins.edge(&mut builder, &[key], edge_h);

        edge_he_map.insert(key, (he_fwd, he_twin));
        if popkern_core::trace::trace_enabled("boolean") {
            eprintln!(
                "  [assemble] edge key {key}: nodes ({na},{nb}) shared={} curve={}",
                matches!(
                    graph.half_edges[sample_ghe].source,
                    EdgeSource::Shared { .. }
                ),
                graph.half_edges[sample_ghe].curve.is_some()
                    || graph.half_edges[graph.half_edges[sample_ghe].twin]
                        .curve
                        .is_some()
            );
        }

        super::assemble_edge_geometry::attach_edge_curve(
            &mut builder,
            graph,
            sample_ghe,
            edge_h,
            na,
            nb,
        );
    }

    let split = super::assemble_split::SplitBuild::new(
        split,
        &mut builder,
        graph,
        &node_to_vertex,
        &mut carry,
        carried,
        &origins,
    );
    // Step 5: Wire fragment loops.
    // Track which half-edges have been used (to handle shared edges).
    // When both fwd and twin are used, create a duplicate edge.
    let mut used_hes: popkern_math::hash::FastHashSet<HalfEdgeHandle> =
        popkern_math::hash::FastHashSet::default();
    let mut used_by: popkern_math::hash::FastHashMap<HalfEdgeHandle, String> =
        popkern_math::hash::FastHashMap::default();

    for &fi in &kept {
        let sel = &selections[fi];
        let frag = &fragments[fi];
        if popkern_core::trace::trace_enabled("boolean") {
            eprintln!(
                "  [assemble] kept fragment {:?} outer {} inner {} flip={} ghes={:?}",
                frag.face,
                frag.outer_loop.len(),
                frag.inner_loops.len(),
                sel.flip,
                frag.outer_loop
            );
        }
        if super::assemble_edge_geometry::encloses_nothing(graph, &edge_he_map, frag) {
            continue;
        }
        assemble_material_audit::trace_material_sides(graph, frag, sel, operands);
        let face_h = builder.add_face(shell);
        carry.face(frag.face, face_h, sel.flip, carried);
        origins.face(&mut builder, fi, face_h);

        // This fragment's face surface — needed to orient installed
        // pcurves by sampled comparison. Installs are scoped to
        // NURBS-chart faces, mirroring the PK-441 graph-split scoping:
        // only there does the projection recompute LOSE exactness
        // (measured: the spring wall's degree-1 borders came back as
        // 23-CP fits and the next boolean's clip miscounted crossings),
        // while analytic charts get exact Linear/Arc pcurves from the
        // tuned recompute — installing graph pcurves on them regressed
        // the chamfered-socket corpus (898 open mesh edges).
        let frag_surface = operands[frag.face.operand.index()]
            .faces
            .get(frag.face.face)
            .and_then(|f| f.surface.as_ref())
            .map(|s| s.geometry.clone());

        // Resolve all graph half-edges to BRep half-edges upfront,
        // before calling builder methods that borrow mutably.
        // Returns the resolved ring plus whether the ring was re-wired
        // REVERSED on a direction conflict — the caller must fold that
        // into the face's orientation flag (a reversed ring flips the
        // face's winding; leaving the flag stale ships a face whose
        // chart shoelace degenerates and whose sigma fallback then
        // lies to every downstream periodic walk — measured: the
        // countersunk bore wall's next boolean failed I4 on both rim
        // branch points, PK-166).
        let mut resolve_loop = |raw_hes: &[usize],
                                flip: bool,
                                builder: &mut BRepBuilder|
         -> (Vec<HalfEdgeHandle>, bool) {
            // Splice out degenerate zero-length hes (their edges were
            // never created).
            let filtered: Vec<usize> = raw_hes
                .iter()
                .copied()
                .filter(|&ghe| {
                    let twin = graph.half_edges[ghe].twin;
                    !is_degenerate_key(ghe.min(twin))
                })
                .collect();
            let raw_hes: &[usize] = &filtered;
            // Dry-run: would the straight mapping conflict with
            // already-wired half-edges? A loop whose directions were
            // consumed by other fragments (the walker may hand a face
            // the twin-direction ring wholesale) is re-wired REVERSED
            // via the twin directions — the same ring with flipped
            // winding, which any loop tolerates. Substituting twins
            // per-half-edge instead breaks the chain (reversed
            // endpoints), and minting duplicates detaches the ring
            // (measured: a star socket in a counterbore floor went
            // non-manifold on all 12 minted edges).
            let straight_conflicts = raw_hes.iter().any(|&raw_ghe| {
                let ghe = if flip {
                    graph.half_edges[raw_ghe].twin
                } else {
                    raw_ghe
                };
                let twin_idx = graph.half_edges[ghe].twin;
                let key = ghe.min(twin_idx);
                match edge_he_map.get(&key) {
                    Some(&(he_fwd, he_twin)) => {
                        let brep_he = if ghe == key { he_fwd } else { he_twin };
                        used_hes.contains(&brep_he)
                    }
                    None => false,
                }
            });
            let reversed_free = raw_hes.iter().all(|&raw_ghe| {
                let ghe = if flip {
                    graph.half_edges[raw_ghe].twin
                } else {
                    raw_ghe
                };
                // Twin direction of this he.
                let ghe = graph.half_edges[ghe].twin;
                let twin_idx = graph.half_edges[ghe].twin;
                let key = ghe.min(twin_idx);
                let free = match edge_he_map.get(&key) {
                    Some(&(he_fwd, he_twin)) => {
                        let brep_he = if ghe == key { he_fwd } else { he_twin };
                        !used_hes.contains(&brep_he)
                    }
                    None => false,
                };
                if !free && popkern_core::trace::trace_enabled("boolean") {
                    eprintln!("  [resolve] reversal blocked at ghe {ghe} (key {key})");
                }
                free
            });
            let (order, extra_twin): (Vec<usize>, bool) = if straight_conflicts && reversed_free {
                if popkern_core::trace::trace_enabled("boolean") {
                    eprintln!(
                        "  [resolve] loop of {} re-wired reversed (direction conflict)",
                        raw_hes.len()
                    );
                }
                (raw_hes.iter().rev().copied().collect(), true)
            } else {
                (raw_hes.to_vec(), false)
            };
            let mut result = Vec::new();
            for &listed in &order {
                let raw_ghe = listed;
                let raw_ghe = if extra_twin {
                    graph.half_edges[raw_ghe].twin
                } else {
                    raw_ghe
                };
                let ghe = if flip {
                    graph.half_edges[raw_ghe].twin
                } else {
                    raw_ghe
                };
                let twin_idx = graph.half_edges[ghe].twin;
                let key = ghe.min(twin_idx);

                let Some(&(he_fwd, he_twin)) = edge_he_map.get(&key) else {
                    if popkern_core::trace::trace_enabled("boolean") {
                        eprintln!(
                            "  [resolve] ghe {ghe} (key {key}): edge NOT IN MAP — dropped from loop"
                        );
                    }
                    continue;
                };

                // fwd follows the MIN half-edge's direction; identity
                // (not node comparison) resolves self-loops and
                // double edges correctly.
                let brep_he = if ghe == key { he_fwd } else { he_twin };

                // The wired half-edge carries THIS fragment's chart (see
                // `assemble_edge_geometry::install_fragment_pcurve`). A
                // seam's two uses lie a period apart: a face turned over
                // runs each the other way on its own side, where the
                // twin's pcurve is the other side's.
                let seam = raw_hes.contains(&raw_ghe) && raw_hes.contains(&ghe);
                let charted = if seam { raw_ghe } else { ghe };
                let install_pcurve = |bld: &mut BRepBuilder, he: HalfEdgeHandle| {
                    super::assemble_edge_geometry::install_fragment_pcurve(
                        bld,
                        he,
                        graph,
                        charted,
                        frag,
                        frag_surface.as_ref(),
                    );
                };
                if let Some(he) = split.half_edge(fi, listed, flip != extra_twin) {
                    used_hes.insert(he);
                    install_pcurve(builder, he);
                    result.push(he);
                } else if !used_hes.contains(&brep_he) {
                    used_hes.insert(brep_he);
                    if popkern_core::trace::trace_enabled("boolean") {
                        used_by.insert(brep_he, format!("{:?} ghe {ghe}", frag.face));
                    }
                    install_pcurve(builder, brep_he);
                    result.push(brep_he);
                } else {
                    // The preferred direction is taken by another
                    // fragment's loop. The twin CANNOT substitute for
                    // an open-chain half-edge — its endpoints are
                    // reversed, so the wired loop breaks exactly there
                    // (measured: a star socket cut into a counterbore
                    // floor lost one ring segment to the swap and the
                    // inner loop failed closure by one star chord).
                    // Twin-substitution is only sound for self-loops
                    // (start == end); everything else mints a fresh
                    // edge pair with the correct orientation.
                    let twin_brep = if brep_he == he_fwd { he_twin } else { he_fwd };
                    let ghe_data = &graph.half_edges[ghe];
                    let is_self_loop = ghe_data.origin == graph.half_edges[ghe_data.twin].origin;
                    if is_self_loop && !used_hes.contains(&twin_brep) {
                        used_hes.insert(twin_brep);
                        install_pcurve(builder, twin_brep);
                        result.push(twin_brep);
                    } else {
                        let origin_node = ghe_data.origin;
                        let end_node = graph.half_edges[ghe_data.twin].origin;
                        if let (Some(&vh_start), Some(&vh_end)) = (
                            node_to_vertex.get(&origin_node),
                            node_to_vertex.get(&end_node),
                        ) {
                            let (dup_edge, dup_fwd, dup_twin) = builder.add_edge(vh_start, vh_end);
                            origins.edge(builder, &[key], dup_edge);
                            let _ = dup_twin;
                            used_hes.insert(dup_fwd);
                            install_pcurve(builder, dup_fwd);
                            result.push(dup_fwd);
                            if popkern_core::trace::trace_enabled("boolean") {
                                eprintln!(
                                    "  [resolve] ghe {ghe} (key {key}) for {:?}: conflict with {} — minted duplicate edge",
                                    frag.face,
                                    used_by.get(&brep_he).cloned().unwrap_or_else(|| "?".into())
                                );
                                // Ring forensics (PK-512): the mint is
                                // the lossy last resort — dump the
                                // whole ring's claim pattern so a
                                // mixed-sense chain (one segment
                                // stitched in the opposite sense) is
                                // visible directly.
                                let mut row = String::new();
                                for &o in &order {
                                    let og = if extra_twin {
                                        graph.half_edges[o].twin
                                    } else {
                                        o
                                    };
                                    let og = if flip { graph.half_edges[og].twin } else { og };
                                    let ot = graph.half_edges[og].twin;
                                    let ok = og.min(ot);
                                    let status = match edge_he_map.get(&ok) {
                                        Some(&(f, t)) => {
                                            let bh = if og == ok { f } else { t };
                                            if used_hes.contains(&bh) {
                                                used_by
                                                    .get(&bh)
                                                    .cloned()
                                                    .unwrap_or_else(|| "used".into())
                                            } else {
                                                "free".into()
                                            }
                                        }
                                        None => "nomap".into(),
                                    };
                                    let src = match &graph.half_edges[og].source {
                                        EdgeSource::Shared { .. } => "S",
                                        EdgeSource::Original(Operand::A, _)
                                        | EdgeSource::Split {
                                            operand: Operand::A,
                                            ..
                                        } => "A",
                                        _ => "B",
                                    };
                                    row.push_str(&format!("{og}{src}[{status}] "));
                                }
                                eprintln!(
                                    "  [resolve-ring] {:?} flip={flip} rev={extra_twin}: {row}",
                                    frag.face
                                );
                            }
                        } else if popkern_core::trace::trace_enabled("boolean") {
                            eprintln!(
                                "  [resolve] ghe {ghe} (key {key}): conflict and nodes unmapped — dropped"
                            );
                        }
                    }
                }
            }
            (result, extra_twin)
        };

        let raw_outer: Vec<usize> = if sel.flip {
            frag.outer_loop.iter().rev().copied().collect()
        } else {
            frag.outer_loop.clone()
        };
        let (outer_hes, outer_rewired_reversed) = resolve_loop(&raw_outer, sel.flip, &mut builder);

        if !outer_hes.is_empty() {
            builder.add_loop(&outer_hes, face_h).map_err(|e| {
                BoolDiagnostics::from_error(
                    BoolError::MergeFailed {
                        stage: format!("{:?}", Stage::Merge),
                        reason: format!("cellular outer loop: {e}"),
                    },
                    Stage::Merge,
                )
            })?;
        }

        for inner in &frag.inner_loops {
            let raw_inner: Vec<usize> = if sel.flip {
                inner.iter().rev().copied().collect()
            } else {
                inner.clone()
            };
            let (inner_hes, _) = resolve_loop(&raw_inner, sel.flip, &mut builder);
            if !inner_hes.is_empty() {
                if let Err(e) = builder.add_inner_loop(&inner_hes, face_h)
                    && popkern_core::trace::trace_enabled("boolean")
                {
                    eprintln!(
                        "  [assemble] add_inner_loop FAILED on {face_h:?} ({} hes): {e}",
                        inner_hes.len()
                    );
                }
            } else if popkern_core::trace::trace_enabled("boolean") {
                eprintln!("  [assemble] inner loop resolved EMPTY on {face_h:?}");
            }
        }

        // Attach surface geometry
        let source_brep = operands[frag.face.operand.index()];
        if let Some(face) = source_brep.faces.get(frag.face.face)
            && let Some(ref surface) = face.surface
        {
            let mut surf = surface.clone();
            if sel.flip != outer_rewired_reversed {
                surf.orientation = !surf.orientation;
            }
            builder.set_face_surface(face_h, surf);
        }
    }

    // Far faces (scoped run): appended before the cleanup, which would
    // drop the frontier edges' still-unwired far sides.
    carry.far_faces(&mut builder, shell, operands, carried)?;

    // Cleanup: remove unwired half-edges, dangling edges, orphan vertices.
    cleanup_unwired(&mut builder);

    // A disconnecting boolean needs one shell/solid per component or
    // the Euler gate rejects the whole (correct) assembly. Declines
    // (nested-AABB ambiguity) keep the single-shell result, which the
    // Euler gate then declines.
    let _ = super::assemble_cleanup::partition_shells(&mut builder);

    Ok(builder.build_unchecked())
}
