//! Whole-body orientation reversal (material-side mirror).
//!
//! Reverses every loop's traversal direction AND flips every stored
//! face orientation flag together, so the interior-left winding
//! invariant (outer loop CCW in UV ⇔ flag true) is preserved by
//! construction while the body's material side mirrors. This is the
//! honest form of the "clone the skin and flip the flags" mirror
//! that shell/offset builders need: flipping flags alone leaves the
//! cloned winding contradicting the flag on every face (the PK-244
//! dishonest-mirror class).
//!
//! Invariants and contract:
//! - Entity counts, handles, loop membership, and twin pairing are
//!   all unchanged — the operation is a pure re-orientation, an
//!   involution (applying it twice restores the original body).
//! - Per fin: `next`/`prev` swap and the origin moves to the old
//!   destination ([`BRep::fin_end`]). Mates remain opposite; a free
//!   edge's single fin reverses like any other.
//! - Pcurves keep their UV image (the trim is identical) and are
//!   REVERSED in place so their parameterization direction follows
//!   the half-edge's new traversal. Endpoint-verifying consumers are
//!   unaffected (endpoints swap with the traversal), but endpoint
//!   verification is IMPOSSIBLE on closed curves — a reversed body
//!   whose rim-circle pcurves still ran the old way fed the boolean
//!   chart substrate embeddings that contradicted the graph
//!   half-edge directions, the periodic seam balance search
//!   exhausted, and both wall and cone fell to the mis-partitioning
//!   3D-Newell fallback (measured, PK-475: the sense-normalized
//!   tip-chamfered rod stranded 4 record sides).
//! - Vertex `outgoing` pointers are re-anchored to a fin that ran into
//!   the vertex: the old outgoing fin's mate, or on a free edge its
//!   loop predecessor.
//! - Edge curves are edge-level (undirected) and unchanged.
//! - Half-edges whose loop has been deleted (e.g. a skin builder
//!   removed a face but kept the shared edge ring) are reversed the
//!   same way — the operation is purely local, so dangling halves
//!   stay mutually consistent with their live twins.

use crate::topology::BRep;

impl BRep {
    /// Mirror the body's material side: reverse every loop's
    /// traversal and flip every face's orientation flag together.
    ///
    /// Preserves winding-flag honesty by construction (both the
    /// winding and the flag negate). Involution: calling twice
    /// restores the original connectivity and flags exactly.
    pub fn reverse_body_orientation(&mut self) {
        // 1. Per half-edge: swap next/prev, move origin to the old
        //    destination. Collect new origins first so the update
        //    does not observe partially-mutated state.
        // A fin that ran into each vertex runs out of it once reversed.
        // Read before anything moves.
        let new_outgoing: Vec<(
            crate::topology::VertexHandle,
            crate::topology::HalfEdgeHandle,
        )> = self
            .vertices
            .iter()
            .filter_map(|(vh, vertex)| {
                let he = self.half_edges.get(vertex.outgoing)?;
                // The mate where there is one (the manifold rule,
                // unchanged), else the loop predecessor (a vertex on a
                // free edge).
                let into = he.mate().or(he.has_loop().then_some(he.prev));
                into.map(|h| (vh, h))
            })
            .collect();
        let new_origins: Vec<(
            crate::topology::HalfEdgeHandle,
            crate::topology::VertexHandle,
        )> = self
            .half_edges
            .keys()
            .filter_map(|handle| self.fin_end(handle).map(|end| (handle, end)))
            .collect();
        for (handle, origin) in new_origins {
            let Some(he) = self.fin_mut(handle) else {
                continue;
            };
            he.origin = origin;
            std::mem::swap(&mut he.next, &mut he.prev);
        }

        // 2. Re-anchor vertex outgoing pointers.
        for (vh, outgoing) in new_outgoing {
            self.vertices.at(vh).outgoing = outgoing;
        }

        // 2b. Reverse every stored pcurve so its parameterization
        //     direction follows the half-edge's new traversal. The UV
        //     image (the trim) is unchanged; only the direction
        //     flips. Without this, closed-curve pcurves (rim circles,
        //     seam-adjacent charts) are undecidable by endpoint
        //     matching and downstream chart embeddings contradict the
        //     reversed half-edge directions.
        let reversed_pcurves: Vec<(
            crate::topology::HalfEdgeHandle,
            crate::geometry::pcurve::Pcurve,
        )> = self
            .half_edges
            .iter()
            .filter_map(|(handle, he)| he.pcurve.as_ref().map(|p| (handle, p.reversed())))
            .collect();
        for (handle, pcurve) in reversed_pcurves {
            self.set_fin_pcurve(handle, Some(pcurve));
        }

        // 3. Flip every stored orientation flag in step with the
        //    winding so honesty is preserved.
        for (_, face) in self.faces.iter_mut() {
            if let Some(sof) = &mut face.surface {
                sof.orientation = !sof.orientation;
            }
        }

        // 4. Swap every edge's canonical half-edge to its twin. Each
        //    half-edge HANDLE now traverses the opposite 3D direction
        //    (its origin moved to the old destination), so the half the
        //    canonical bit points at would traverse the stored curve
        //    BACKWARD — breaking both the canonical-origin-at-t_start
        //    convention (PK-303) and the closed-edge pcurve direction
        //    rule (`recompute_face_pcurves`: canonical half = forward).
        //    Leaving the bit unswapped made every pcurve re-authoring
        //    of a reversed skin wind its loops against the (flipped)
        //    orientation flags — WindingDishonest on shell/offset
        //    assembly output while the un-re-authored body looked fine.
        //    A free edge has no other fin: its one fin now runs the
        //    curve backward, so the curve's range turns instead.
        let canonical_swaps: Vec<(
            crate::topology::EdgeHandle,
            Option<crate::topology::HalfEdgeHandle>,
        )> = self
            .edges
            .iter()
            .map(|(eh, edge)| (eh, self.mate(edge.half_edge)))
            .collect();
        for (eh, mate) in canonical_swaps {
            match mate {
                Some(twin) => self.edges.at(eh).half_edge = twin,
                None => {
                    if let Some(curve) = self.edge_mut(eh).and_then(|e| e.curve.as_mut()) {
                        std::mem::swap(&mut curve.t_start, &mut curve.t_end);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
#[path = "brep_reverse_orientation_tests.rs"]
mod brep_reverse_orientation_tests;
