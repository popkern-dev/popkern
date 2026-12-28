//! Tiny edges: the one step that takes them out.
//!
//! The curves are cut and every end stands on a vertex of the vertex table;
//! no face has been walked. An edge whose two ends the table made one vertex,
//! and which goes nowhere from it, bounds nothing: left in, the walk turns
//! round in it. They are listed first, each with why it may go, and then all
//! taken out. No pass looks for them again in the finished body.
//!
//! Short is no reason. An edge between two vertices stays, however short: the
//! table held its ends apart.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::mechanism::Mechanism;

use super::graph::{EdgeSource, IntersectionGraph};
use crate::decision::BoolDecision;
use crate::tolerance_zone::consequences::{Collapse, collapse_of};

/// Why a tiny edge may go.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TinyEdgeReason {
    /// Part of a curve the bodies meet in, all of it within its vertex.
    CurveWithinVertex,
    /// Part of such a curve running out from its vertex and back along
    /// itself: it parts nothing from nothing.
    CurveOutAndBack,
    /// An edge of an operand, or a piece of one, all of it within its
    /// vertex.
    EdgeWithinVertex,
}

/// An edge taken out before the faces were walked.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TinyEdge {
    /// The vertex it becomes.
    pub at: Point3,
    /// The farthest it strays from there.
    pub extent: f64,
    /// Why it may go.
    pub reason: TinyEdgeReason,
}

/// Takes `graph`'s tiny edges out, each recorded
/// ([`BoolDecision::TinyEdgeCollapsed`]). `reaches` are the vertices the
/// table grew and how far each reaches, `reach` how far any other does.
pub(crate) fn collapse_tiny_edges(
    graph: &mut IntersectionGraph,
    reaches: &[(Point3, f64)],
    reach: f64,
) -> usize {
    if !popkern_core::mechanism::enabled(Mechanism::TinyEdges) {
        return 0;
    }
    let listed = list(graph, reaches, reach);
    for &(half_edge, edge) in &listed {
        take_out(graph, half_edge);
        popkern_core::decision::emit(BoolDecision::TinyEdgeCollapsed(edge));
    }
    listed.len()
}

/// The tiny edges of `graph`, by one half-edge of each.
fn list(
    graph: &IntersectionGraph,
    reaches: &[(Point3, f64)],
    reach: f64,
) -> Vec<(usize, TinyEdge)> {
    let mut listed = Vec::new();
    for (i, half) in graph.half_edges.iter().enumerate() {
        let twin = &graph.half_edges[half.twin];
        if half.twin < i || half.origin != twin.origin {
            continue;
        }
        let at = graph.nodes[half.origin].position;
        // Its own reach, not the zone of a touch there: that is where the
        // surfaces lie together, and a loop in it is a loop.
        let grown = reaches
            .iter()
            .filter(|(a, _)| a.distance_to(&at) <= 1e-3 * reach);
        let within = grown.map(|&(_, r)| r).fold(reach, f64::max);
        // An edge with no curve runs straight between its ends.
        let (kind, extent) =
            half.curve
                .as_ref()
                .or(twin.curve.as_ref())
                .map_or((Collapse::MicroEdge, 0.0), |c| {
                    collapse_of(
                        |s| c.geometry.point_at(c.t_start + (c.t_end - c.t_start) * s),
                        at,
                        within,
                    )
                });
        let reason = match (&half.source, kind) {
            (_, Collapse::Loop) => None,
            (EdgeSource::Shared { .. }, Collapse::MicroEdge) => {
                Some(TinyEdgeReason::CurveWithinVertex)
            }
            (EdgeSource::Shared { .. }, Collapse::Spur) => Some(TinyEdgeReason::CurveOutAndBack),
            (EdgeSource::Original(..) | EdgeSource::Split { .. }, Collapse::MicroEdge) => {
                Some(TinyEdgeReason::EdgeWithinVertex)
            }
            // An operand's own edge is a boundary of its faces, whatever
            // its shape.
            (EdgeSource::Original(..) | EdgeSource::Split { .. }, Collapse::Spur) => None,
        };
        listed.extend(reason.map(|reason| (i, TinyEdge { at, extent, reason })));
    }
    listed
}

/// Takes both sides of an edge off every face and off its vertex.
fn take_out(graph: &mut IntersectionGraph, half_edge: usize) {
    let sides = [half_edge, graph.half_edges[half_edge].twin];
    // A curve's two sides are each on both of its faces.
    for face in sides
        .map(|h| graph.half_edges[h].face)
        .into_iter()
        .flatten()
    {
        if let Some(edges) = graph.face_edges.get_mut(&face) {
            edges.retain(|h| !sides.contains(h));
        }
    }
    for h in sides {
        let origin = graph.half_edges[h].origin;
        graph.nodes[origin].outgoing.retain(|&o| o != h);
        graph.half_edges[h].face = None;
    }
}

#[cfg(test)]
#[path = "tiny_edges_tests.rs"]
mod tests;
