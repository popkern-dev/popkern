//! mef — Make Edge, Face
//! kef — Kill Edge, Face

use crate::error::CoreError;
use crate::euler::contract::EulerTopologyCounts;
use crate::topology::{
    BRep, Edge, EdgeHandle, Face, FaceHandle, HalfEdge, HalfEdgeHandle, Loop, LoopHandle,
};

/// Result of the mef (Make Edge, Face) operator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MefResult {
    /// The newly created edge.
    pub edge: EdgeHandle,
    /// The newly created face.
    pub face: FaceHandle,
    /// The newly created loop (on the new face).
    pub loop_: LoopHandle,
    /// Half-edge from origin(he1) to origin(he2).
    pub half_edge: HalfEdgeHandle,
    /// Half-edge from origin(he2) to origin(he1) (twin).
    pub half_edge_twin: HalfEdgeHandle,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KefResult {
    pub removed_edge: EdgeHandle,
    pub removed_face: FaceHandle,
    pub removed_loop: LoopHandle,
    pub removed_half_edge: HalfEdgeHandle,
    pub removed_half_edge_twin: HalfEdgeHandle,
    pub surviving_loop: LoopHandle,
}

impl BRep {
    /// Make Edge, Face — splits a face by connecting two vertices in the same loop.
    ///
    /// Creates a new edge connecting `origin(he1)` to `origin(he2)`, splitting
    /// the face into two. The new face inherits the parent face's surface
    /// geometry. The old face keeps the half-edges from `new_he` onward
    /// (through `he2`), and the new face gets the half-edges from `new_he_twin`
    /// onward (through `he1`).
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if `he1` or `he2` handles are invalid.
    /// - [`CoreError::PreconditionFailed`] if `he1` and `he2` are the same,
    ///   or not in the same loop.
    #[track_caller]
    pub fn mef(
        &mut self,
        he1: HalfEdgeHandle,
        he2: HalfEdgeHandle,
    ) -> Result<MefResult, CoreError> {
        let before = EulerTopologyCounts::from_brep(self);
        let old_loop = self
            .half_edges
            .get(he1)
            .ok_or_else(|| CoreError::InvalidHandle("he1 handle is invalid".into()))?
            .loop_;
        let mut candidate = self.clone();
        let result = candidate.apply_mef(he1, he2)?;
        {
            let hes: Vec<crate::topology::HalfEdgeHandle> =
                [he1, he2, result.half_edge, result.half_edge_twin].to_vec();
            let vs: Vec<crate::topology::VertexHandle> = [].to_vec();
            let before = crate::euler::contract::link_defects(self, &hes, &vs);
            crate::euler::contract::verify_links(
                &candidate,
                crate::error::TopologyOperation::Mef,
                &before,
                &hes,
                &vs,
            )?;
        }
        candidate.verify_mef_postconditions(before, result, old_loop)?;
        *self = candidate;
        Ok(result)
    }

    /// [`BRep::mef`] unverified, for compound operators (extrude).
    #[track_caller]
    pub(crate) fn apply_mef(
        &mut self,
        he1: HalfEdgeHandle,
        he2: HalfEdgeHandle,
    ) -> Result<MefResult, CoreError> {
        let he1_data = self
            .half_edges
            .get(he1)
            .ok_or_else(|| CoreError::InvalidHandle("he1 handle is invalid".into()))?;
        let he2_data = self
            .half_edges
            .get(he2)
            .ok_or_else(|| CoreError::InvalidHandle("he2 handle is invalid".into()))?;

        if he1 == he2 {
            return Err(CoreError::PreconditionFailed(
                "he1 and he2 must be distinct".into(),
            ));
        }

        if he1_data.loop_ != he2_data.loop_ {
            return Err(CoreError::PreconditionFailed(
                "he1 and he2 must be in the same loop".into(),
            ));
        }

        let old_loop = he1_data.loop_;
        let old_face = self.loops[old_loop].face;
        // The new face lies beside the old one: same sides.
        let shell = self.faces[old_face].sides();

        let v1 = he1_data.origin;
        let v2 = he2_data.origin;
        let he1_prev = he1_data.prev;
        let he2_prev = he2_data.prev;

        // Create the edge.
        let edge = self.insert_edge_tracked(Edge {
            half_edge: Default::default(),
            curve: None,
            name: None,
            tolerance: None,
            canonical: Default::default(),
            role: Default::default(),
        });

        // Create new face (inherits parent surface).
        let new_face = self.faces.insert(Face {
            outer_loop: Default::default(),
            inner_loops: vec![],
            back: shell.back,
            front: shell.front,
            surface: self.faces[old_face].surface.clone(),
            name: None,
            tolerance: None,
            role: Default::default(),
        });
        self.split_from(new_face, old_face);

        // Create new loop for the new face.
        let new_loop = self.loops.insert(Loop::new(Default::default(), new_face));

        // Create new_he: v1 -> v2 (stays with old loop)
        let new_he = self.half_edges.insert(HalfEdge {
            origin: v1,
            ring: crate::topology::RadialLinks::alone(),
            next: he2,
            prev: he1_prev,
            edge,
            loop_: old_loop,
            pcurve: None,
        });

        // Create new_he_twin: v2 -> v1 (goes to new loop)
        let new_he_twin = self.half_edges.insert(HalfEdge {
            origin: v2,
            ring: crate::topology::RadialLinks::pair(new_he),
            next: he1,
            prev: he2_prev,
            edge,
            loop_: new_loop,
            pcurve: None,
        });

        // Patch new_he's twin.
        self.half_edges.at(new_he).set_mate(new_he_twin);

        // Wire prev/next pointers.
        self.half_edges.at(he1_prev).next = new_he;
        self.half_edges.at(he2_prev).next = new_he_twin;
        self.half_edges.at(he1).prev = new_he_twin;
        self.half_edges.at(he2).prev = new_he;

        // Walk the cycle starting from new_he_twin, set all half-edges' loop to new_loop.
        let mut cursor = new_he_twin;
        loop {
            self.half_edges.at(cursor).loop_ = new_loop;
            cursor = self.half_edges[cursor].next;
            if cursor == new_he_twin {
                break;
            }
        }

        // Update old loop's half_edge to new_he.
        self.loops.at(old_loop).half_edge = new_he;

        // Update new loop's half_edge to new_he_twin.
        self.loops.at(new_loop).half_edge = new_he_twin;

        // Update new face's outer_loop.
        self.faces.at(new_face).outer_loop = new_loop;

        // Update edge's half_edge.
        self.edges.at(edge).half_edge = new_he;

        // The postcondition check's negative control (tests only).
        #[cfg(test)]
        if crate::euler::contract::fault::mef_miswire()
            && let Some(beside) = self.half_edges[he1].mate()
        {
            self.half_edges[beside].ring.prev = new_he;
        }

        Ok(MefResult {
            edge,
            face: new_face,
            loop_: new_loop,
            half_edge: new_he,
            half_edge_twin: new_he_twin,
        })
    }

    /// Kill Edge, Face — inverse of mef.
    ///
    /// Removes the edge identified by `half_edge` and merges the two faces
    /// separated by it into one.
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if the half-edge handle is invalid.
    /// - [`CoreError::PreconditionFailed`] if the half-edge and its twin are
    ///   in the same loop (not separating two faces).
    pub fn kef(&mut self, half_edge: HalfEdgeHandle) -> Result<KefResult, CoreError> {
        let before = EulerTopologyCounts::from_brep(self);
        let mut candidate = self.clone();
        let result = candidate.apply_kef(half_edge)?;
        {
            let hes: Vec<crate::topology::HalfEdgeHandle> =
                crate::euler::contract::loop_seeds(&candidate, &[result.surviving_loop]).to_vec();
            let vs: Vec<crate::topology::VertexHandle> = [].to_vec();
            let before = crate::euler::contract::link_defects(self, &hes, &vs);
            crate::euler::contract::verify_links(
                &candidate,
                crate::error::TopologyOperation::Kef,
                &before,
                &hes,
                &vs,
            )?;
        }
        candidate.verify_kef_postconditions(before, result)?;
        *self = candidate;
        Ok(result)
    }

    fn apply_kef(&mut self, half_edge: HalfEdgeHandle) -> Result<KefResult, CoreError> {
        let he_data = self
            .half_edges
            .get(half_edge)
            .ok_or_else(|| CoreError::InvalidHandle("half_edge handle is invalid".into()))?;

        let he_twin_handle = self.require_mate(half_edge)?;
        let edge_handle = he_data.edge;
        let he_prev = he_data.prev;
        let he_loop = he_data.loop_;
        let he_origin = he_data.origin;

        let twin_data = self
            .half_edges
            .get(he_twin_handle)
            .ok_or_else(|| CoreError::InvalidHandle("twin half_edge handle is invalid".into()))?;

        let twin_prev = twin_data.prev;
        let twin_next = twin_data.next;
        let twin_loop = twin_data.loop_;
        let twin_origin = twin_data.origin;
        let he_next_via_twin = twin_next;

        // Precondition: they must be in different loops (different faces).
        if he_loop == twin_loop {
            return Err(CoreError::PreconditionFailed(
                "half_edge and twin must be in different loops/faces".into(),
            ));
        }

        // Determine which loop/face survives and which is killed.
        // The twin's loop/face is killed; the half_edge's loop/face survives.
        let surviving_loop = he_loop;
        let killed_loop = twin_loop;
        let killed_face = self.loops[killed_loop].face;

        // Unsplice: reconnect around the removed half-edges.
        // he_prev -> twin_next (skip over half_edge)
        // twin_prev -> he's next (skip over twin) — but he's next is he2 from mef context
        let he_next = self.half_edges[half_edge].next;

        self.half_edges.at(he_prev).next = he_next_via_twin;
        self.half_edges.at(he_next_via_twin).prev = he_prev;
        self.half_edges.at(twin_prev).next = he_next;
        self.half_edges.at(he_next).prev = twin_prev;

        // Walk the surviving loop and set all half-edges to surviving_loop.
        let start = he_next_via_twin;
        let mut cursor = start;
        loop {
            self.half_edges.at(cursor).loop_ = surviving_loop;
            cursor = self.half_edges[cursor].next;
            if cursor == start {
                break;
            }
        }

        // Update surviving loop's half_edge (in case it pointed to a removed one).
        self.loops.at(surviving_loop).half_edge = he_next_via_twin;

        // Both endpoint vertices survive kef; re-point any `outgoing`
        // that referenced a removed half-edge. `twin_next` originates
        // at `half_edge`'s origin and `he_next` at the twin's origin,
        // and both survive the unsplice (the different-loops
        // precondition rules out either being one of the removed
        // pair). Leaving these stale silently disables every
        // downstream vertex-star walk that starts at `outgoing`
        // (PK-232: tier-2 anchor collection returned false before
        // inspecting a single face).
        if let Some(v) = self.vertices.get_mut(he_origin)
            && (v.outgoing == half_edge || v.outgoing == he_twin_handle)
        {
            v.outgoing = he_next_via_twin;
        }
        if let Some(v) = self.vertices.get_mut(twin_origin)
            && (v.outgoing == half_edge || v.outgoing == he_twin_handle)
        {
            v.outgoing = he_next;
        }

        // Transfer the killed face's REMAINING loops to the survivor:
        // removing the face without re-homing them orphans inner
        // loops (loop.face → dead handle); the exporter and every
        // per-face walker skip loops no face lists (measured: two
        // orphaned inner rims = once-used STEP edges, OCC free-bound
        // wires, and mesh holes on the torus × torus union).
        let surviving_face = self.loops[surviving_loop].face;
        let transferred: Vec<LoopHandle> = {
            let killed = &self.faces[killed_face];
            std::iter::once(killed.outer_loop)
                .chain(killed.inner_loops.iter().copied())
                .filter(|&l| l != killed_loop && self.loops.contains_key(l))
                .collect()
        };
        for lh in transferred {
            self.loops.at(lh).face = surviving_face;
            let surv = &mut self.faces.at(surviving_face);
            if surv.outer_loop != lh && !surv.inner_loops.contains(&lh) {
                surv.inner_loops.push(lh);
            }
        }

        // Remove entities.
        self.half_edges.remove(half_edge);
        self.half_edges.remove(he_twin_handle);
        self.merge_into(surviving_face, killed_face);
        self.edges.remove(edge_handle);
        self.loops.remove(killed_loop);
        self.faces.remove(killed_face);

        Ok(KefResult {
            removed_edge: edge_handle,
            removed_face: killed_face,
            removed_loop: killed_loop,
            removed_half_edge: half_edge,
            removed_half_edge_twin: he_twin_handle,
            surviving_loop,
        })
    }
}

#[cfg(test)]
#[path = "mef_tests.rs"]
mod tests;
