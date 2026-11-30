//! Splitting inserted records at the T-junctions the vertex table
//! decided (plan §4.3: an interior incidence in a group is a pave on
//! that record).
//!
//! The graph's own pass (`split_shared_edges_at_nodes`) finds the same
//! junctions after the fact, testing every node against every record
//! edge; with the table deciding vertices, each record arrives knowing
//! its paves, and the pass is left to the graph's own identity (a
//! declined table, or `POPKERN_VERTEX_TABLE=0`). Common-block scenes
//! once kept it (suite 22: every junction the table missed was in
//! one); the misses were operand edges split at edge-face hits off
//! their face, which the graph now leaves whole
//! (`candidates::interfering_hits`).

use popkern_core::geometry::Point3;

use popkern_core::topology::EdgeHandle;

use super::graph::{EdgeSource, IntersectionGraph, NodeSource};

/// Split each inserted record at its paves: `records` holds a record's
/// forward half-edge and its paves by ascending curve parameter. A
/// pave's node is the graph node within `tolerance` of the pave's
/// anchor, minted there when none is. With `at_parameter` the record
/// splits at the pave's own parameter (the vertex table's foot, which
/// it measured the vertex's reach to); without, at the curve's point
/// nearest the node (the partition's crossings snap their anchors to a
/// node up to twenty tolerances off the pass). Returns the splits made.
pub(crate) fn split_records_at_paves(
    graph: &mut IntersectionGraph,
    records: &[(usize, &[(f64, Point3)])],
    tolerance: f64,
    at_parameter: bool,
) -> usize {
    let mut splits = 0;
    for &(fwd, paves) in records {
        // Each split keeps the head on the parent half-edge and puts
        // the tail on a new pair, so the next pave (further along)
        // lies on the newest tail.
        let mut tail = fwd;
        for &(s, anchor) in paves {
            let node = graph
                .find_node(&anchor, tolerance)
                .unwrap_or_else(|| graph.add_node(anchor, NodeSource::Intersection));
            let twin = graph.half_edges[tail].twin;
            if graph.half_edges[tail].origin == node || graph.half_edges[twin].origin == node {
                continue;
            }
            let next = graph.half_edges.len();
            let split = if at_parameter {
                super::graph_split_node::split_at_existing_node_at(graph, tail, node, s)
            } else {
                super::graph_split_node::split_at_existing_node(graph, tail, node)
            };
            if split {
                tail = next;
                splits += 1;
            }
        }
    }
    splits
}

/// Split operand edges where records end on them mid-span: each of
/// `paves` names the operand (0 = A), the edge and the vertex. The
/// vertex's node is the graph node within `tolerance` of it (a record
/// end, so it exists); the piece of the edge it lies on, by the graph's
/// own on-edge test, is split there with its pcurves cut (`breps`).
/// Returns the splits made.
pub(crate) fn split_operand_edges_at_paves(
    graph: &mut IntersectionGraph,
    paves: &[(usize, EdgeHandle, Point3)],
    tolerance: f64,
    breps: Option<(&[&popkern_core::topology::BRep], f64)>,
) -> usize {
    let mut splits = 0;
    for &(operand, edge, at) in paves {
        let Some(node) = graph.find_node(&at, tolerance) else {
            continue;
        };
        let pos = graph.nodes[node].position;
        let piece = (0..graph.half_edges.len()).find(|&i| {
            let he = &graph.half_edges[i];
            let of_edge = match he.source {
                EdgeSource::Original(o, e)
                | EdgeSource::Split {
                    operand: o,
                    original: e,
                } => operand == o.index() && e == edge,
                EdgeSource::Shared { .. } => false,
            };
            of_edge
                && i < he.twin
                && he.origin != node
                && graph.half_edges[he.twin].origin != node
                && super::graph_split_shared::node_on_edge(graph, i, pos, tolerance)
        });
        if let Some(i) = piece
            && super::graph_split_node::split_at_existing_node_with_pcurves(graph, i, node, breps)
        {
            splits += 1;
        }
    }
    splits
}

/// Whether an operand edge took a vertex (`split_operand_edge_at`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EdgeAtVertex {
    /// A piece of the edge was split at it.
    Split,
    /// A piece of the edge already ends at its node.
    Already,
    /// No piece of the edge holds it within the tolerance.
    Off,
}

/// Split operand edge `edge` of `operand` at `at`: its node is the node
/// at `at` exactly or within `tolerance`, minted at `at` when none is
/// and a piece holds it; the piece holding it by the graph's on-edge test
/// is split there with its pcurves cut (`breps`).
pub(crate) fn split_operand_edge_at(
    graph: &mut IntersectionGraph,
    (operand, edge): (usize, EdgeHandle),
    at: Point3,
    tolerance: f64,
    breps: Option<(&[&popkern_core::topology::BRep], f64)>,
) -> EdgeAtVertex {
    let of_edge = |he: &super::graph::GraphHalfEdge| match he.source {
        EdgeSource::Original(o, e)
        | EdgeSource::Split {
            operand: o,
            original: e,
        } => operand == o.index() && e == edge,
        EdgeSource::Shared { .. } => false,
    };
    let found = graph
        .find_node_exact(&at)
        .or_else(|| graph.find_node(&at, tolerance));
    if let Some(n) = found
        && graph
            .half_edges
            .iter()
            .any(|he| of_edge(he) && he.origin == n)
    {
        return EdgeAtVertex::Already;
    }
    let pos = found.map_or(at, |n| graph.nodes[n].position);
    let piece = (0..graph.half_edges.len()).find(|&i| {
        let he = &graph.half_edges[i];
        of_edge(he)
            && i < he.twin
            && super::graph_split_shared::node_on_edge(graph, i, pos, tolerance)
    });
    let Some(i) = piece else {
        return EdgeAtVertex::Off;
    };
    let node = found.unwrap_or_else(|| graph.add_node(at, NodeSource::Intersection));
    if super::graph_split_node::split_at_existing_node_with_pcurves(graph, i, node, breps) {
        EdgeAtVertex::Split
    } else {
        EdgeAtVertex::Off
    }
}

/// Split operand edges at the vertex table's hits: each of `paves`
/// names the operand, the edge, the hit's group anchor and the hit's own
/// place. The edge takes the anchor where it holds it within
/// `tolerance` (one node for the vertex), else the hit's own place (a
/// group spread past the snap, a step of 1.5 tolerances bridged by a
/// record end's ball: moving the edge onto the anchor would carry it
/// off its faces). Returns the splits made.
pub(crate) fn split_operand_edges_at_hits(
    graph: &mut IntersectionGraph,
    paves: &[(usize, EdgeHandle, Point3, Point3)],
    tolerance: f64,
    breps: Option<(&[&popkern_core::topology::BRep], f64)>,
) -> usize {
    let mut splits = 0;
    for &(operand, edge, anchor, own) in paves {
        if anchor != own
            && split_operand_edge_at(graph, (operand, edge), anchor, tolerance, breps)
                != EdgeAtVertex::Off
        {
            splits += 1;
            continue;
        }
        // At its own place as the graph's identity splits a hit: the
        // piece holding it unless it lies on a node.
        let cls = super::graph_split::classify_endpoint(graph, &own, tolerance);
        if let super::graph_split::EndpointClass::OnEdge(he, _) = cls {
            super::graph_split::split_graph_edge_with_pcurves(graph, he, own, breps);
            splits += 1;
            continue;
        }
        // A tolerant edge: its curve lies up to its own tolerance off
        // its faces, and the hit, refined onto the faces, as far off
        // the curve. The edge is known, so its pieces are tested within
        // that tolerance, past the snap.
        let reach = edge_tolerance(breps, operand, edge).max(tolerance);
        if reach > tolerance
            && split_operand_edge_at(graph, (operand, edge), own, reach, breps) != EdgeAtVertex::Off
        {
            splits += 1;
        }
    }
    splits
}

/// The tolerance `edge` of `operand` records (zero when unknown): an
/// edge fitted through a surface intersection carries its fit
/// deviation, scaled with the body.
pub(crate) fn edge_tolerance(
    breps: Option<(&[&popkern_core::topology::BRep], f64)>,
    operand: usize,
    edge: EdgeHandle,
) -> f64 {
    breps
        .and_then(|(bodies, _)| bodies.get(operand))
        .and_then(|body| body.edges.get(edge))
        .and_then(|e| e.tolerance)
        .unwrap_or(0.0)
}

#[cfg(test)]
#[path = "graph_paves_tests.rs"]
mod tests;
