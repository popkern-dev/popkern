//! Order-independent BRep assembly from selected graph fragments.
//!
//! All edges are made before any loop is wired, in the order of their
//! graph keys: the result does not depend on the order the fragments come
//! in. Which graph edges are one edge was decided where they were made
//! ([`Links`]); each edge's two sides are given out once ([`EdgeSides`]).

use std::collections::BTreeMap;

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::{
    constructors::builder::BRepBuilder,
    topology::{BRep, HalfEdgeHandle, VertexHandle},
};

use super::edge_sides::{EdgeSides, settle};
use crate::complex::links::Links;
use crate::error::{BoolDiagnostics, BoolError, Stage};
use crate::merge::fragment_classify::FragmentSelection;
use crate::merge::graph::IntersectionGraph;
use crate::merge::walk::Fragment;

/// Assemble a BRep from selected fragments using order-independent edge creation.
///
/// 1. Collect all vertices needed by kept fragments
/// 2. Collect all unique edges (canonical: min_node, max_node)
/// 3. Create all vertices and edges upfront
/// 4. Wire fragment loops using the pre-created edges
/// 5. Attach surface geometry
/// `carried` receives result edges built from UNSPLIT original edges.
/// `open` says the result is a sheet, whose boundary edges keep one side.
///
/// # Errors
///
/// [`BoolError::UnmatchedSide`] where an edge's sides are not both taken,
/// or one is wanted twice.
#[path = "assemble_material_audit.rs"]
mod assemble_material_audit;

#[allow(clippy::too_many_arguments)]
pub(crate) fn cellular_assemble(
    graph: &IntersectionGraph,
    (fragments, links): (&[Fragment], &Links),
    selections: &[FragmentSelection],
    operands: &[&BRep],
    open: bool,
    carried: &mut crate::serve_region::Carried,
    far: super::assemble_far_carry::FarCarry<'_>,
    split: Option<&crate::complex::split_plan::SplitPlan>,
) -> Result<BRep, BoolDiagnostics> {
    let mut carry = super::assemble_far_carry::Carry::new(far);
    let mut builder = BRepBuilder::new();
    super::assemble_edge_geometry::carry_imprecision_ceiling(builder.brep_mut(), operands);
    let solid = builder.add_solid();
    let shell = builder.add_shell(solid);
    let origins = super::assemble_origins::GraphOrigins::new(graph, fragments, links, operands);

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

    // Step 3: the edges to build, by the key that stands for each, with the
    // kept fragments' own keys for it. A key is a graph edge's identity,
    // min(he, twin), and not its node pair: the two arcs of a split circle
    // join the same nodes, and a closed curve joins a node to itself.
    // Edges of no length have no key and are left out of the loops too.
    let mut kept_keys: Vec<usize> = kept
        .iter()
        .flat_map(|&fi| {
            let inner = fragments[fi].inner_loops.iter().flatten();
            fragments[fi].outer_loop.iter().chain(inner)
        })
        .map(|&h| h.min(graph.half_edges[h].twin))
        .collect();
    kept_keys.sort_unstable();
    kept_keys.dedup();
    let mut to_build: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for key in kept_keys {
        if let Some((stands, _)) = links.edge(graph, key) {
            to_build.entry(stands).or_default().push(key);
        }
    }

    // Step 4: Create them, each on the curve of the first kept key.
    let mut sides = EdgeSides::default();
    let mut in_order: Vec<(usize, Vec<usize>)> = to_build.into_iter().collect();
    in_order.sort_by_key(|(_, keys)| keys[0]);
    for (stands, keys) in in_order {
        let key = keys[0];
        let na = graph.half_edges[key].origin;
        let nb = graph.half_edges[graph.half_edges[key].twin].origin;
        let (edge_h, forward, back) = builder.add_edge(node_to_vertex[&na], node_to_vertex[&nb]);
        carry.edge(&graph.half_edges[key].source, edge_h, carried);
        origins.edge(&mut builder, &keys, edge_h);
        let along = links.edge(graph, key).is_none_or(|(_, along)| along);
        sides.add(
            stands,
            if along {
                (forward, back)
            } else {
                (back, forward)
            },
        );
        super::assemble_edge_geometry::attach_edge_curve(&mut builder, graph, key, edge_h, na, nb);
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
        if super::assemble_edge_geometry::encloses_nothing(graph, links, frag) {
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

        // A flipped fragment runs each loop backwards, on the edges' other
        // sides.
        let mut wire = |ring: &[usize], builder: &mut BRepBuilder| {
            let mut out: Vec<HalfEdgeHandle> = Vec::with_capacity(ring.len());
            let order: Vec<usize> = match sel.flip {
                true => ring.iter().rev().copied().collect(),
                false => ring.to_vec(),
            };
            for listed in order {
                let twin = graph.half_edges[listed].twin;
                let half = if sel.flip { twin } else { listed };
                let planned = split.half_edge(fi, listed, sel.flip);
                let side = planned.or_else(|| {
                    let (stands, along) = links.edge(graph, half)?;
                    sides.of(stands, along)
                });
                // An edge of no length has no side to take.
                let Some(side) = side else {
                    continue;
                };
                sides.take(builder.brep(), side)?;
                // The side carries THIS fragment's chart (see
                // `install_fragment_pcurve`). A seam's two uses lie a
                // period apart: a face turned over runs each the other way
                // on its own side, where the twin's pcurve is the other
                // side's.
                let seam = ring.contains(&listed) && ring.contains(&half);
                super::assemble_edge_geometry::install_fragment_pcurve(
                    builder,
                    side,
                    graph,
                    if seam { listed } else { half },
                    frag,
                    frag_surface.as_ref(),
                );
                out.push(side);
            }
            Ok::<_, BoolError>(out)
        };
        let declined = |error| BoolDiagnostics::from_error(error, Stage::Merge);
        let failed = |reason: String| {
            BoolDiagnostics::from_error(
                BoolError::MergeFailed {
                    stage: format!("{:?}", Stage::Merge),
                    reason,
                },
                Stage::Merge,
            )
        };
        let outer = wire(&frag.outer_loop, &mut builder).map_err(declined)?;
        if !outer.is_empty() {
            builder
                .add_loop(&outer, face_h)
                .map_err(|e| failed(format!("cellular outer loop: {e}")))?;
        }
        for ring in &frag.inner_loops {
            let inner = wire(ring, &mut builder).map_err(declined)?;
            if !inner.is_empty() {
                builder
                    .add_inner_loop(&inner, face_h)
                    .map_err(|e| failed(format!("cellular inner loop: {e}")))?;
            }
        }

        // Attach surface geometry
        let source_brep = operands[frag.face.operand.index()];
        if let Some(face) = source_brep.faces.get(frag.face.face)
            && let Some(ref surface) = face.surface
        {
            let mut surf = surface.clone();
            if sel.flip {
                surf.orientation = !surf.orientation;
            }
            builder.set_face_surface(face_h, surf);
        }
    }

    // Far faces (scoped run): appended before the cleanup, which would
    // drop the frontier edges' still-unwired far sides.
    carry.far_faces(&mut builder, shell, operands, carried)?;

    settle(&mut builder, open).map_err(|e| BoolDiagnostics::from_error(e, Stage::Merge))?;

    // A disconnecting boolean needs one shell/solid per component or
    // the Euler gate rejects the whole (correct) assembly. Declines
    // (nested-AABB ambiguity) keep the single-shell result, which the
    // Euler gate then declines.
    let _ = super::assemble_cleanup::partition_shells(&mut builder);

    Ok(builder.build_unchecked())
}
