//! A decided vertex records how far its edges' ends lie from it
//! (PK-1181).
//!
//! The vertex table joins candidates within their tolerances into one
//! vertex at the group's anchor, growing the group's tolerance to cover
//! every member; a record split there by a member it passes within the
//! reach of ends at the anchor though its curve passes beside it. The
//! assembly builds the vertex at the anchor and the edges on their
//! curves, so an edge's end can lie off its vertex by up to the group's
//! tolerance: measured, two balls whose rims cut a box's top exactly a
//! tolerance apart, the second ball's rim split at the first ball's
//! seam vertex 1.0000006e-6 off it, and the result's loop read open
//! against the bare tolerance. Each vertex at an anchor takes, as its
//! tolerance, the farthest of its edges' ends (no farther than the
//! group's tolerance: the resolution's decision, not a repair), as an
//! imported curve's end off its vertex records the file's precision
//! (PK-639) and a glued contact's end its distance (PK-1170), plus the
//! edge's own tube (contract item 1: a vertex's ball holds its edges'
//! ends and tubes; the tolerance policy stamps it).

use popkern_core::geometry::Point3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::topology::tolerance_policy::Touched;

/// Give each vertex of `body` at an anchor of `reaches` the tolerance
/// its edges' ends and tubes need (contract item 1), absorbing end gaps
/// no farther than the anchor's grown tolerance (the resolution's
/// decision, not a repair): the tolerance policy measures and stamps.
pub(super) fn record_vertex_reaches(body: &mut BRep, reaches: &[(Point3, f64)]) {
    let linear = Tolerance::default().linear();
    if reaches.iter().all(|&(_, t)| t <= linear) {
        return;
    }
    let at_anchor = |p: &Point3| {
        reaches
            .iter()
            .filter(|(a, _)| a.distance_to(p) <= 1e-3 * linear)
            .map(|&(_, t)| t)
            .fold(None, |m: Option<f64>, t| Some(m.map_or(t, |m| m.max(t))))
    };
    let mut touched = Touched::default();
    for (v, vx) in &body.vertices {
        if let Some(cap) = at_anchor(&vx.position) {
            touched.vertices.insert(v);
            touched.gap_caps.push((v, cap));
        }
    }
    body.settle_tolerances(&touched);
}

/// Give each graph node a decided vertex anchors the zone the vertex
/// grew to, where that passes the linear tolerance (`snap` finds the
/// node at the anchor), and each node at a touch of `bodies` the touch's
/// (`touch_zone`): the walk reads run directions past it.
pub(crate) fn record_node_zones(
    graph: &mut crate::merge::graph::IntersectionGraph,
    bodies: &[&BRep],
    reaches: &[(Point3, f64)],
    snap: f64,
) {
    graph.node_zones = super::touch_zone::touch_zones(graph, bodies);
    for &(anchor, zone) in reaches {
        if zone <= graph.linear {
            continue;
        }
        if let Some(node) = graph.find_node(&anchor, snap) {
            let z = graph.node_zones.entry(node).or_insert(0.0);
            *z = z.max(zone);
        }
    }
}

#[cfg(test)]
#[path = "vertex_reach_tests.rs"]
mod tests;
