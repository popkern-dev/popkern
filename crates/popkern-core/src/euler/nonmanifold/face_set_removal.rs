//! A closed set of faces taken out of a body where it touches the rest
//! only at vertices (a sliver shell a boolean dropped under the
//! tolerance, `popkern-bool` `postprocess::thin_pieces`).
//!
//! [`BRep::piece_bodies`] keeps a set of faces touching another at a
//! vertex in one piece with it, as it must for a general body; this is
//! the removal that set needs: the faces go with their loops and fins,
//! the edges only they use, and the vertices no kept fin or vertex loop
//! uses; a vertex both sides used stays, its `outgoing` re-anchored on a
//! kept fin leaving it.

use popkern_math::hash::FastHashSet as HashSet;

use super::EulerError;
use crate::topology::{BRep, FaceHandle};

impl BRep {
    /// This body less `drop`: its faces, their loops and fins, then
    /// every edge and vertex no kept fin or vertex loop uses (a vertex
    /// still used keeps its handle, its `outgoing` moved to a kept fin);
    /// shells and regions left empty go with their last face.
    ///
    /// # Errors
    ///
    /// [`EulerError::NotSplittable`] when a fin of a dropped face shares
    /// an edge, or radial or loop links, with a kept fin: the set must
    /// touch the rest at vertices alone.
    pub fn without_faces_touching_at_vertices(
        &self,
        drop: &[FaceHandle],
    ) -> Result<BRep, EulerError> {
        let drop: HashSet<FaceHandle> = drop.iter().copied().collect();
        let fins: HashSet<_> = self
            .half_edges
            .iter()
            .filter(|(_, h)| {
                self.loops
                    .get(h.loop_)
                    .is_some_and(|l| drop.contains(&l.face))
            })
            .map(|(h, _)| h)
            .collect();
        let edges: HashSet<_> = fins.iter().map(|&h| self.half_edges[h].edge).collect();
        for (h, he) in &self.half_edges {
            let dropped = fins.contains(&h);
            if !dropped && edges.contains(&he.edge) {
                return Err(EulerError::NotSplittable {
                    reason: "a dropped face shares an edge with a kept one",
                });
            }
            let links = [he.ring.next, he.ring.prev, he.next, he.prev];
            if dropped
                && links
                    .iter()
                    .any(|l| self.half_edges.contains_key(*l) && !fins.contains(l))
            {
                return Err(EulerError::NotSplittable {
                    reason: "a dropped fin links to a kept one",
                });
            }
        }
        let mut out = self.clone();
        let loops: Vec<_> = out
            .loops
            .iter()
            .filter(|(_, l)| drop.contains(&l.face))
            .map(|(h, _)| h)
            .collect();
        out.half_edges.retain(|h, _| !fins.contains(&h));
        for l in loops {
            out.loops.remove(l);
        }
        let faces: Vec<FaceHandle> = out.faces.keys().filter(|f| drop.contains(f)).collect();
        for f in faces {
            out.remove_face_reanchored(f);
        }
        out.edges.retain(|e, _| !edges.contains(&e));
        let mut leaving = popkern_math::hash::FastHashMap::default();
        for (h, he) in &out.half_edges {
            leaving.entry(he.origin).or_insert(h);
        }
        let lone: HashSet<_> = out.loops.values().filter_map(|l| l.vertex).collect();
        out.vertices
            .retain(|v, _| leaving.contains_key(&v) || lone.contains(&v));
        for (v, vertex) in out.vertices.iter_mut() {
            if fins.contains(&vertex.outgoing)
                && let Some(&h) = leaving.get(&v)
            {
                vertex.outgoing = h;
            }
        }
        let live: HashSet<_> = out.half_edges.keys().collect();
        out.surface_boundary_hints.retain(|h, _| live.contains(h));
        out.surface_boundary_declines
            .retain(|h, _| live.contains(h));
        out.surface_boundary_audit_events
            .retain(|e| live.contains(&e.half_edge));
        out.face_use_pcurves
            .retain(|k, _| !drop.contains(&k.face) && live.contains(&k.half_edge));
        Ok(out)
    }
}

#[cfg(test)]
#[path = "face_set_removal_tests.rs"]
mod tests;
