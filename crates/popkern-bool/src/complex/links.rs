//! What a boolean's cut found to be one thing.
//!
//! Cutting two bodies makes things that belong together: a piece of one
//! body's edge and the crossing that runs along it, two copies of a patch
//! both bodies have, a ring filed apart from the piece it is the hole of.
//! Each is found once, here, where the pieces are made. The cell complex,
//! the assembler and the history of the result all read these links; none
//! of them looks for a partner itself, so none of them can answer
//! differently.

use std::collections::BTreeMap;

use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::topology::BRep;

use super::hole_phantoms::{hole_filling_fragments, rejoin_own_holes};
use super::same_domain::same_domain_groups;
use super::spans::{SpanRep, reach_of, unify_spans};
use super::thin_patch::is_one_patch;
use crate::merge::graph::IntersectionGraph;
use crate::merge::walk::Fragment;

/// The pieces of a cut graph that are one.
#[derive(Debug, Clone, Default)]
pub(crate) struct Links {
    /// Each edge key the fragments use (none degenerate), with the key that
    /// stands for all that are one edge with it.
    pub edges: BTreeMap<usize, SpanRep>,
    /// Fragments that are copies of one patch, the one that stands for them
    /// first; every fragment is in one group, but for those that only fill
    /// a hole of their own face.
    pub copies: Vec<Vec<usize>>,
}

impl Links {
    /// The links of `graph` and its `fragments`, and the fragments with
    /// each hole filed apart given back to its piece.
    pub(crate) fn of(
        graph: &IntersectionGraph,
        fragments: Vec<Fragment>,
        operands: &[&BRep],
    ) -> (Vec<Fragment>, Self) {
        let mut edges = unify_spans(operands, graph, &fragments, graph.linear);
        if !enabled(Mechanism::EdgeLinks) {
            for (&key, rep) in &mut edges {
                *rep = SpanRep::itself(key);
            }
        }
        // Giving a hole back moves a loop, and leaves the edges in use.
        let fragments = rejoin_own_holes(graph, &fragments, operands, &edges).unwrap_or(fragments);
        let fillers = hole_filling_fragments(graph, &fragments, operands, &edges);
        let reach = reach_of(graph.linear);
        let mut copies = same_domain_groups(
            graph,
            &fragments,
            &edges,
            &graph.coincident_faces,
            &|x, y| is_one_patch(graph, (x, y), &edges, operands, reach),
        );
        for group in &mut copies {
            group.retain(|&f| !fillers[f]);
        }
        copies.retain(|group| !group.is_empty());
        (fragments, Self { edges, copies })
    }

    /// The edge graph half-edge `half_edge` stands on, by the key for it,
    /// and whether it runs that key's way. `None` where it has no length.
    pub(crate) fn edge(
        &self,
        graph: &IntersectionGraph,
        half_edge: usize,
    ) -> Option<(usize, bool)> {
        let key = half_edge.min(graph.half_edges[half_edge].twin);
        let rep = self.edges.get(&key)?;
        Some((rep.key, (half_edge == key) == rep.same_dir))
    }
}
