//! Validation's link checks for one entity at a time, and for a
//! neighbourhood (FD2 S5, design `check-reports.md` §8): what a topology
//! operator checks after its change. The global checks
//! (`half_edge_checks.rs`) are these predicates over every entity, so the
//! local and the global check cannot disagree about one half-edge.

use crate::error::ValidationError;
use crate::topology::{BRep, HalfEdgeHandle, LoopHandle, VertexHandle};

impl BRep {
    /// A fin's radial ring broken: a link to no live fin, a fin of another
    /// edge, or one that does not link back (check 2's predicate).
    pub(crate) fn pairing_defect(&self, h: HalfEdgeHandle) -> Option<ValidationError> {
        use slotmap::Key;
        let he = self.half_edges.get(h)?;
        let ring = he.ring;
        if ring.next.is_null() && ring.prev.is_null() {
            return None;
        }
        let broken = Some(ValidationError::BrokenTwin { half_edge: h });
        let (Some(next), Some(prev)) = (
            self.half_edges.get(ring.next),
            self.half_edges.get(ring.prev),
        ) else {
            return broken;
        };
        (next.ring.prev != h || prev.ring.next != h || next.edge != he.edge || prev.edge != he.edge)
            .then_some(ValidationError::BrokenTwin { half_edge: h })
    }

    /// A half-edge ending elsewhere than its successor starts (check 3b's
    /// predicate; free edges and construction residuals are out of scope).
    pub(crate) fn junction_defect(&self, h: HalfEdgeHandle) -> Option<ValidationError> {
        let he = self.half_edges.get(h)?;
        if self.is_free_edge(he.edge) || self.is_construction_residual_fin(he) {
            return None;
        }
        // Where the fin ends is `fin_end`'s answer, the one authority: its
        // mate's origin, or where a mate leaves the same vertex (two
        // sheets of opposite orientation glued on one edge) its loop's
        // successor, so such a fin has no junction to disagree with.
        he.mate().and_then(|m| self.half_edges.get(m))?;
        let end = self.fin_end(h)?;
        let next = self.half_edges.get(he.next)?;
        (end != next.origin).then_some(ValidationError::LoopJunctionMismatch {
            half_edge: h,
            next: he.next,
            loop_: he.loop_,
            end,
            next_origin: next.origin,
        })
    }

    /// A vertex whose outgoing half-edge does not leave it, or is gone
    /// while half-edges still leave it (check 4's predicate; `incident`
    /// says whether any does).
    pub(crate) fn vertex_defect(&self, v: VertexHandle, incident: bool) -> Option<ValidationError> {
        let data = self.vertices.get(v)?;
        let outgoing = data.outgoing;
        let bad = match self.half_edges.get(outgoing) {
            Some(he) => he.origin != v,
            None => outgoing != HalfEdgeHandle::default() || incident,
        };
        bad.then_some(ValidationError::InconsistentVertex {
            vertex: v,
            half_edge: outgoing,
        })
    }

    /// The cycle of `loop_` broken: a walk from its half-edge that leaves
    /// the loop, meets a dead handle, or does not return within the body's
    /// half-edge count.
    pub(crate) fn loop_cycle_defect(&self, loop_: LoopHandle) -> Option<ValidationError> {
        let start = self.loops.get(loop_)?.half_edge;
        let first = self.half_edges.get(start)?; // an empty loop: nothing to walk
        if self.is_construction_residual_fin(first) {
            return None;
        }
        let broken = Some(ValidationError::BrokenCycle {
            half_edge: start,
            loop_,
        });
        let mut cursor = first.next;
        for _ in 0..=self.half_edges.len() {
            if cursor == start {
                return None;
            }
            match self.half_edges.get(cursor) {
                Some(he) if he.loop_ == loop_ => cursor = he.next,
                _ => return broken,
            }
        }
        broken
    }

    /// Every link defect in the neighbourhood of `half_edges` and
    /// `vertices`, as far as an operator's own change reaches: the fins
    /// given, their predecessors and successors and every fin of their
    /// edges (rings and junctions checked), the loops those lie on (each
    /// cycle walked once: an operator must leave its loops closed), and
    /// the vertices given with the fins' origins. A defect elsewhere on
    /// the same loop is the surrounding construction's, not the
    /// operator's (operators run mid-surgery; a loop may still be
    /// rebuilding around them). The neighbourhood is read from what an
    /// operator was given and returned, never from its own bookkeeping.
    pub(crate) fn local_link_defects(
        &self,
        half_edges: &[HalfEdgeHandle],
        vertices: &[VertexHandle],
    ) -> Vec<ValidationError> {
        let mut fins: Vec<HalfEdgeHandle> = Vec::new();
        for &h in half_edges {
            let Some(he) = self.half_edges.get(h) else {
                continue;
            };
            fins.extend([h, he.next, he.prev, he.ring.next, he.ring.prev]);
            if self.edges.contains_key(he.edge) {
                fins.extend(self.edge_fins(he.edge));
            }
        }
        fins.retain(|h| self.half_edges.contains_key(*h));
        fins.sort();
        fins.dedup();
        let mut defects = Vec::new();
        let mut loops: Vec<LoopHandle> = fins
            .iter()
            .filter_map(|h| self.half_edges.get(*h).map(|he| he.loop_))
            .filter(|l| self.loops.contains_key(*l))
            .collect();
        loops.sort();
        loops.dedup();
        defects.extend(loops.iter().filter_map(|l| self.loop_cycle_defect(*l)));
        for &h in &fins {
            defects.extend(self.pairing_defect(h));
            defects.extend(self.junction_defect(h));
        }
        let mut seen: Vec<VertexHandle> = vertices.to_vec();
        seen.extend(
            fins.iter()
                .filter_map(|h| self.half_edges.get(*h).map(|he| he.origin)),
        );
        seen.sort();
        seen.dedup();
        for v in seen {
            let incident = fins
                .iter()
                .any(|h| self.half_edges.get(*h).is_some_and(|he| he.origin == v));
            defects.extend(self.vertex_defect(v, incident));
        }
        defects
    }

    /// Whether a fin's edge or face is retired construction scaffolding.
    pub(crate) fn is_construction_residual_fin(&self, he: &crate::topology::HalfEdge) -> bool {
        self.half_edge_is_construction_residual_for_cycle_validation(he)
    }
}

#[cfg(test)]
#[path = "local_links_tests.rs"]
mod tests;
