//! The graph nodes an assembly keeps.

use crate::merge::graph::IntersectionGraph;
use crate::merge::walk::Fragment;

/// The graph nodes at either end of the edges bounding `fragments`.
pub(super) fn nodes_of<'a>(
    graph: &IntersectionGraph,
    fragments: impl Iterator<Item = &'a Fragment>,
) -> std::collections::BTreeSet<usize> {
    let mut nodes = std::collections::BTreeSet::new();
    for fragment in fragments {
        let holes = fragment.inner_loops.iter().flatten();
        for &h in fragment.outer_loop.iter().chain(holes) {
            nodes.insert(graph.half_edges[h].origin);
            nodes.insert(graph.half_edges[graph.half_edges[h].twin].origin);
        }
    }
    nodes
}
