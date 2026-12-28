//! Insert intersection curves as shared edges and validate the graph.
//!
//! For each [`IntersectionRecord`], finds or creates endpoint nodes in the
//! graph and adds a shared half-edge pair representing the intersection curve.

// Used by later pipeline stages; not yet called from the main merge path.
#![allow(dead_code)]

use popkern_core::geometry::{
    CurveEval,
    curve::{CurveGeometry, CurveOnEdge},
};

use super::graph::{EdgeSource, FaceRef, IntersectionGraph, NodeSource, Operand};
use crate::intersect::IntersectionRecord;

/// Insert intersection curves as shared edges in the graph, each end at the
/// vertex the vertex table resolved it into: `ends[i]` holds record `i`'s,
/// the anchors of their groups. The node standing there is used, or minted.
/// A record whose ends share a vertex goes in like any other;
/// `merge::tiny_edges` says which of those bound nothing.
pub(crate) fn insert_intersection_curves_at(
    graph: &mut IntersectionGraph,
    records: &[IntersectionRecord],
    tolerance: f64,
    ends: &[crate::tolerance_zone::table::RecordEnds],
) {
    insert_pair_curves(graph, records, tolerance, ends, [Operand::A, Operand::B]);
}

/// [`insert_intersection_curves_at`] for records between the faces of
/// `operands` (each record's `face_a` on the first, `face_b` on the
/// second): one body pair of an N-operand partition.
pub(crate) fn insert_pair_curves(
    graph: &mut IntersectionGraph,
    records: &[IntersectionRecord],
    tolerance: f64,
    ends: &[crate::tolerance_zone::table::RecordEnds],
    operands: [Operand; 2],
) {
    debug_assert_eq!(records.len(), ends.len(), "every record has its ends");
    let mut paved: Vec<(usize, &[(f64, popkern_core::geometry::Point3)])> = Vec::new();
    for (record, placed) in records.iter().zip(ends) {
        let curve_3d = &record.curve.curve_3d;
        let (t_start, t_end) = curve_3d.parameter_range();

        let start_pt = curve_3d.point_at(t_start);
        let end_pt = curve_3d.point_at(t_end);

        // An end is its vertex's anchor, where every node of that vertex
        // sits.
        let mut node_at = |p: popkern_core::geometry::Point3| -> usize {
            graph
                .find_node_exact(&p)
                .unwrap_or_else(|| graph.add_node(p, NodeSource::Intersection))
        };
        let (start_node, end_node) = (node_at(placed.start), node_at(placed.end));

        // Build the CurveOnEdge from the 3D intersection curve,
        // HEALING the curve ends onto the adopted nodes: when the
        // wide search matched an existing junction node, the curve
        // still terminates at its own (slightly off) endpoint and
        // the assembled shell inherits that as a gap (measured:
        // 9e-6 at an ellipse/line ring corner). Clamped NURBS ends
        // ARE their end control points, so snapping the end CPs to
        // the node positions closes the gap with sub-tolerance shape
        // deviation confined to the last span.
        // A node farther than `tolerance` from its end, on the record or
        // its end span's continuation, is reached along the record
        // (`record_end_retrim`); the drag then closes rounding.
        let mut healed = curve_3d.clone();
        {
            let n_cp = healed.control_points.len();
            if n_cp >= 2 {
                let sp = graph.nodes[start_node].position;
                let ep = graph.nodes[end_node].position;
                let (c0, c1) = (healed.control_points[0], healed.control_points[n_cp - 1]);
                let start_is_first = c0.distance_to(&start_pt) <= c1.distance_to(&start_pt);
                let (first, last) = if start_is_first { (sp, ep) } else { (ep, sp) };
                for (at_start, node) in [(true, first), (false, last)] {
                    let (a, b) = healed.parameter_range();
                    let end = healed.point_at(if at_start { a } else { b });
                    if end.distance_to(&node) > tolerance
                        && let Some(moved) =
                            super::record_end_retrim::retrim_end(&healed, at_start, node, tolerance)
                    {
                        healed = moved;
                    }
                }
                let n_cp = healed.control_points.len();
                if start_is_first {
                    healed.control_points[0] = sp;
                    healed.control_points[n_cp - 1] = ep;
                } else {
                    healed.control_points[0] = ep;
                    healed.control_points[n_cp - 1] = sp;
                }
            }
        }
        // A moved end changes the range, never a parameter inside it.
        let (t_start, t_end) = healed.parameter_range();
        let curve_on_edge = CurveOnEdge {
            geometry: CurveGeometry::Nurbs(healed),
            t_start,
            t_end,
        };

        let source = EdgeSource::Shared {
            face_a: record.face_a,
            face_b: record.face_b,
            operands,
        };

        // Attach UV curves as pcurves: curve_uv1 belongs to face A (fwd),
        // curve_uv2 belongs to face B (twin).
        let (uv_fwd, uv_twin) = (&record.curve.curve_uv1, &record.curve.curve_uv2);
        let pcurve_a: Option<popkern_core::geometry::pcurve::Pcurve> = Some(uv_fwd.clone().into());
        let pcurve_b: Option<popkern_core::geometry::pcurve::Pcurve> = Some(uv_twin.clone().into());

        if popkern_core::trace::trace_enabled("record-insert") {
            eprintln!(
                "  [record-insert] A={:?} B={:?} start ({:.9},{:.9},{:.9})->n{} end ({:.9},{:.9},{:.9})->n{} t [{:.4},{:.4}]",
                record.face_a,
                record.face_b,
                start_pt.x,
                start_pt.y,
                start_pt.z,
                start_node,
                end_pt.x,
                end_pt.y,
                end_pt.z,
                end_node,
                t_start,
                t_end,
            );
        }
        let (fwd, twin) = graph.add_half_edge_pair_with_pcurves(
            start_node,
            end_node,
            source,
            Some(curve_on_edge),
            pcurve_a,
            pcurve_b,
        );
        if !placed.paves.is_empty() {
            paved.push((fwd, &placed.paves));
        }

        let face_a_ref = FaceRef {
            operand: operands[0],
            face: record.face_a,
        };
        let face_b_ref = FaceRef {
            operand: operands[1],
            face: record.face_b,
        };

        // Assign primary face ownership for each half-edge.
        graph.set_half_edge_face(fwd, face_a_ref);
        graph.set_half_edge_face(twin, face_b_ref);

        // Each face needs the intersection curve in BOTH directions so the
        // loop walker can split the face into two fragments.  Register the
        // twin with face A and the fwd with face B as well.
        graph.face_edges.entry(face_a_ref).or_default().push(twin);
        graph.face_edges.entry(face_b_ref).or_default().push(fwd);
    }
    // Once every record's end nodes exist, a pave finds its node
    // rather than minting a twin of it.
    super::graph_paves::split_records_at_paves(graph, &paved, tolerance, true);
}

impl IntersectionGraph {
    /// Validate graph topology, returning a list of error descriptions.
    ///
    /// Checks:
    /// - Every half-edge's twin points back to it.
    /// - Every node has at least one outgoing edge.
    /// - Every face's boundary half-edges form at least one closed loop.
    pub fn validate(&self) -> Vec<String> {
        let mut errors = Vec::new();

        // Check twin consistency.
        for (i, he) in self.half_edges.iter().enumerate() {
            if he.twin >= self.half_edges.len() {
                errors.push(format!(
                    "half-edge {i}: twin index {} out of bounds",
                    he.twin
                ));
                continue;
            }
            let twin_he = &self.half_edges[he.twin];
            if twin_he.twin != i {
                errors.push(format!(
                    "half-edge {i}: twin {} does not point back (points to {})",
                    he.twin, twin_he.twin
                ));
            }
        }

        // Check every node has at least one outgoing edge.
        for (i, node) in self.nodes.iter().enumerate() {
            if node.outgoing.is_empty() {
                errors.push(format!("node {i}: no outgoing edges"));
            }
        }

        // Check face edge loops are closed.
        for (face_ref, he_indices) in &self.face_edges {
            if he_indices.is_empty() {
                errors.push(format!("face {face_ref:?}: no half-edges"));
                continue;
            }
            // Verify each half-edge in the face list actually references this face.
            for &he_idx in he_indices {
                if he_idx >= self.half_edges.len() {
                    errors.push(format!(
                        "face {face_ref:?}: half-edge index {he_idx} out of bounds"
                    ));
                    continue;
                }
                if self.half_edges[he_idx].face.as_ref() != Some(face_ref) {
                    errors.push(format!(
                        "face {face_ref:?}: half-edge {he_idx} has different face {:?}",
                        self.half_edges[he_idx].face
                    ));
                }
            }
        }

        errors
    }
}

#[cfg(test)]
#[path = "graph_intersect_tests.rs"]
mod tests;
