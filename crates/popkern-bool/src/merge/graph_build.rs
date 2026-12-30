//! Insert original BRep topology into the intersection graph.
//!
//! Copies vertices, edges, and face-loop structure from one operand's BRep
//! into the shared [`IntersectionGraph`], deduplicating vertices by position.

// Some helpers are used only by census/diagnostic paths.
#![allow(dead_code)]

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::topology::{BRep, HalfEdgeHandle, VertexHandle};
use popkern_core::validation::CanonicalForwardState;

use super::graph::{EdgeSource, FaceRef, IntersectionGraph, NodeSource, Operand};

/// Insert all topology from a BRep operand into the graph.
///
/// Returns `(vertex_map, half_edge_map)` mapping original handles to graph
/// indices (node indices and half-edge indices respectively).
pub(crate) fn insert_operand_topology(
    graph: &mut IntersectionGraph,
    brep: &BRep,
    operand: Operand,
    tolerance: f64,
) -> (HashMap<VertexHandle, usize>, HashMap<HalfEdgeHandle, usize>) {
    insert_operand_topology_scoped(graph, brep, operand, tolerance, None, None)
}

/// [`insert_operand_topology`] restricted to the `active` faces (local
/// boolean scope, PK-814): only their vertices and edges become graph
/// entities and only their loops are assigned. An edge between an active
/// and a far face (a frontier edge) is inserted with its far side left
/// faceless; the assembler carries the far faces the operation keeps, and
/// the rest form no fragment (PK-816).
///
/// A vertex in `anchors` (the vertex table's, `operand_vertex_anchors`)
/// takes the node at its anchor, so two operands' vertices the table
/// resolved together share one; the rest snap within `tolerance`.
pub(crate) fn insert_operand_topology_scoped(
    graph: &mut IntersectionGraph,
    brep: &BRep,
    operand: Operand,
    tolerance: f64,
    scope: Option<&crate::scope::ActiveScope>,
    anchors: Option<&HashMap<VertexHandle, popkern_core::geometry::Point3>>,
) -> (HashMap<VertexHandle, usize>, HashMap<HalfEdgeHandle, usize>) {
    let mut vertex_map: HashMap<VertexHandle, usize> = HashMap::default();
    let mut he_map: HashMap<HalfEdgeHandle, usize> = HashMap::default();
    let active = scope.map(|s| &s.active);
    let holes: popkern_math::hash::FastHashSet<popkern_core::topology::LoopHandle> = scope
        .map(|s| s.far_holes.values().flatten().copied().collect())
        .unwrap_or_default();
    // In scope: on an active face, and not on one of its far holes.
    let in_scope = |he: HalfEdgeHandle| {
        let Some(h) = brep.half_edges.get(he) else {
            return active.is_none();
        };
        active.is_none_or(|set| {
            !holes.contains(&h.loop_)
                && brep
                    .loops
                    .get(h.loop_)
                    .is_some_and(|l| set.contains(&l.face))
        })
    };
    let scoped_vertices: Option<popkern_math::hash::FastHashSet<VertexHandle>> = active.map(|_| {
        brep.half_edges
            .iter()
            .filter(|(h, _)| in_scope(*h))
            .map(|(_, he)| he.origin)
            .collect()
    });

    // 1. Insert all vertices as nodes (dedup by position).
    for (vh, vertex) in &brep.vertices {
        if scoped_vertices
            .as_ref()
            .is_some_and(|set| !set.contains(&vh))
        {
            continue;
        }
        let source = NodeSource::Original(operand, vh);
        if let Some(&at) = anchors.and_then(|m| m.get(&vh)) {
            let node = graph
                .find_node_exact(&at)
                .unwrap_or_else(|| graph.add_node(at, source));
            vertex_map.insert(vh, node);
            graph.hold_vertex(node, operand, vh);
            continue;
        }
        let node_idx = if let Some(existing) = graph.find_node(&vertex.position, tolerance) {
            let d = graph.nodes[existing].position.distance_to(&vertex.position);
            crate::complex_shadow::subsumed_pass_fired(
                "snap_operand_vertex",
                usize::from(d > 0.0),
                d,
            );
            existing
        } else {
            graph.add_node(vertex.position, source)
        };
        vertex_map.insert(vh, node_idx);
        graph.hold_vertex(node_idx, operand, vh);
    }
    for (vh, node) in &vertex_map {
        if let Some(ball) = brep.vertices[*vh].tolerance {
            let widest = graph.vertex_balls.entry(*node).or_insert(ball);
            *widest = widest.max(ball);
        }
    }

    // 2. Insert all edges as half-edge pairs.
    //
    // PK-478 stage 4: a closed edge's first fin runs its curve
    // (`BRep::fin_along_curve`). The canonical-forward audit reads the
    // fins' pcurves for an operand that breaks that.
    let canonical_audit: HashMap<popkern_core::topology::EdgeHandle, CanonicalForwardState> = brep
        .audit_canonical_forward()
        .into_iter()
        .map(|v| (v.edge, v.state))
        .collect();
    for (eh, edge) in &brep.edges {
        let he_h = edge.half_edge;
        let he = &brep.half_edges[he_h];
        // The graph is built from manifold operands: every edge has a
        // mate (a free edge here is a broken operand).
        let Some(twin_h) = he.mate() else {
            continue;
        };

        // Skip if we already inserted this edge (both half-edges mapped).
        if he_map.contains_key(&he_h) {
            continue;
        }
        if active.is_some() && !in_scope(he_h) && !in_scope(twin_h) {
            continue;
        }

        let twin_he = &brep.half_edges[twin_h];

        let start_node = vertex_map[&he.origin];
        let end_node = vertex_map[&twin_he.origin];

        let source = EdgeSource::Original(operand, eh);
        if let Some(t) = edge.tolerance {
            graph.edge_tolerances.insert((operand, eh), t);
        }

        // The chart embedding orients a run by the graph pair's curve
        // window (its forward side runs the curve), and a closed edge's
        // two ends are one node, so the side its fins are mapped to is
        // their direction. The first fin runs the curve by convention;
        // an operand whose pcurves contradict that maps the other way,
        // or both rims of a bore wall wind one way and every match on it
        // is mirrored (PK-465). Seam edges are exempt: their sides are
        // chart branches of one face.
        let is_seam = {
            let face_of = |lh| brep.loops.get(lh).map(|l| l.face);
            face_of(he.loop_) == face_of(twin_he.loop_)
        };
        let canonical_forward = if start_node == end_node && !is_seam {
            use CanonicalForwardState as S;
            // A violated edge swaps sides only when the first fin's own
            // pcurve lies: there the embedding falls back to the pair's
            // curve window. With honest pcurves it already runs the
            // loop's way, and weld partners key on side identity.
            let lying = matches!(
                canonical_audit.get(&eh),
                Some(S::ViolatedByChain { lying_half_edge }) if *lying_half_edge == he_h
            );
            if popkern_core::trace::trace_enabled("boolean") {
                eprintln!(
                    "  [closed-side] {operand:?} edge {eh:?} canonical-forward {}",
                    !lying
                );
            }
            !lying
        } else {
            true
        };

        let (pcurve_fwd, pcurve_twin) = if canonical_forward {
            (he.pcurve.clone(), twin_he.pcurve.clone())
        } else {
            (twin_he.pcurve.clone(), he.pcurve.clone())
        };

        let (fwd_idx, twin_idx) = graph.add_half_edge_pair_with_pcurves(
            start_node,
            end_node,
            source,
            edge.curve.clone(),
            pcurve_fwd,
            pcurve_twin,
        );

        if canonical_forward {
            he_map.insert(he_h, fwd_idx);
            he_map.insert(twin_h, twin_idx);
        } else {
            he_map.insert(he_h, twin_idx);
            he_map.insert(twin_h, fwd_idx);
        }
    }

    // 3. Assign faces to half-edges by walking loops.
    for (fh, face) in &brep.faces {
        if active.is_some_and(|set| !set.contains(&fh)) {
            continue;
        }
        let face_ref = FaceRef { operand, face: fh };

        // Walk outer loop.
        walk_loop_and_assign(graph, brep, face.outer_loop, face_ref, &he_map);

        // Walk inner loops (a scoped run's far holes stay out).
        for &inner_loop_h in face.inner_loops.iter().filter(|l| !holes.contains(l)) {
            walk_loop_and_assign(graph, brep, inner_loop_h, face_ref, &he_map);
        }
    }

    (vertex_map, he_map)
}

/// Walk a loop in the BRep and assign the face to each half-edge in the graph.
fn walk_loop_and_assign(
    graph: &mut IntersectionGraph,
    brep: &BRep,
    loop_h: popkern_core::topology::LoopHandle,
    face_ref: FaceRef,
    he_map: &HashMap<HalfEdgeHandle, usize>,
) {
    let start_he = brep.loops[loop_h].half_edge;
    let mut current = start_he;
    let limit = brep.half_edges.len() + 1;
    for _ in 0..limit {
        if let Some(&graph_he_idx) = he_map.get(&current) {
            graph.set_half_edge_face(graph_he_idx, face_ref);
        }
        current = brep.half_edges[current].next;
        if current == start_he {
            break;
        }
    }
}

impl IntersectionGraph {
    /// Node `node` holds `operand`'s vertex `v`.
    pub fn hold_vertex(&mut self, node: usize, operand: Operand, v: VertexHandle) {
        self.node_vertices
            .entry(node)
            .or_default()
            .push((operand, v));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insert_cube_topology() {
        let cube = BRep::unit_cube().unwrap();
        let mut graph = IntersectionGraph::new();

        let (vertex_map, he_map) = insert_operand_topology(&mut graph, &cube, Operand::A, 1e-6);

        // A cube has 8 vertices, 12 edges (24 half-edges), 6 faces.
        assert_eq!(graph.nodes.len(), 8, "Expected 8 nodes for a cube");
        assert_eq!(vertex_map.len(), 8);

        assert_eq!(
            graph.half_edges.len(),
            24,
            "Expected 24 half-edges (12 edge pairs) for a cube"
        );
        assert_eq!(he_map.len(), 24);

        assert_eq!(graph.face_edges.len(), 6, "Expected 6 faces in face_edges");

        // Each face of a cube has 4 half-edges.
        for (face_ref, he_indices) in &graph.face_edges {
            assert_eq!(
                he_indices.len(),
                4,
                "Face {:?} should have 4 half-edges, got {}",
                face_ref,
                he_indices.len()
            );
        }
    }

    #[test]
    fn insert_cube_vertex_dedup() {
        // Insert the same cube twice as A and B — vertices should be deduplicated.
        let cube = BRep::unit_cube().unwrap();
        let mut graph = IntersectionGraph::new();

        let (vm_a, _) = insert_operand_topology(&mut graph, &cube, Operand::A, 1e-6);
        let (vm_b, _) = insert_operand_topology(&mut graph, &cube, Operand::B, 1e-6);

        // Both operands share the same 8 positions, so we should still have 8 nodes.
        assert_eq!(graph.nodes.len(), 8);
        assert_eq!(vm_a.len(), 8);
        assert_eq!(vm_b.len(), 8);
    }

    #[test]
    fn inserted_edges_have_curves() {
        let cube = BRep::unit_cube().unwrap();
        let mut graph = IntersectionGraph::new();
        let (_, he_map) = insert_operand_topology(&mut graph, &cube, Operand::A, 1e-6);

        // Each edge in the cube should have geometry.
        // The forward half-edge of each pair carries the curve.
        let edges_with_curves = graph
            .half_edges
            .iter()
            .filter(|he| he.curve.is_some())
            .count();

        // 12 edges, each pair has 1 curve on the forward half-edge.
        assert_eq!(
            edges_with_curves, 12,
            "Expected 12 half-edges with curves (one per edge pair)"
        );

        // Verify he_map covers all BRep half-edges.
        assert_eq!(he_map.len(), cube.half_edges.len());
    }
}
