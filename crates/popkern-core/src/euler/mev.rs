//! mev — Make Edge, Vertex
//! kev — Kill Edge, Vertex

use crate::error::CoreError;
use crate::euler::contract::EulerTopologyCounts;
use crate::geometry::Point3;
use crate::topology::RadialLinks;
use crate::topology::{
    BRep, Edge, EdgeHandle, HalfEdge, HalfEdgeHandle, LoopHandle, Vertex, VertexHandle,
};

/// Result of the mev / mev_at_vertex operators.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MevResult {
    /// The newly created vertex.
    pub vertex: VertexHandle,
    /// The newly created edge.
    pub edge: EdgeHandle,
    /// Half-edge from existing vertex to new vertex.
    pub half_edge: HalfEdgeHandle,
    /// Half-edge from new vertex to existing vertex (twin).
    pub half_edge_twin: HalfEdgeHandle,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KevResult {
    pub vertex: VertexHandle,
    pub edge: EdgeHandle,
    pub half_edge: HalfEdgeHandle,
    pub half_edge_twin: HalfEdgeHandle,
    pub loop_: LoopHandle,
}

impl BRep {
    /// Make Edge, Vertex at a bare vertex — creates the first edge in a degenerate loop.
    ///
    /// Used after `mvfs` when the loop has no half-edges yet.
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if `vertex` or `loop_` handles are invalid.
    /// - [`CoreError::PreconditionFailed`] if the loop already has half-edges.
    pub fn mev_at_vertex(
        &mut self,
        vertex: VertexHandle,
        loop_: LoopHandle,
        position: Point3,
    ) -> Result<MevResult, CoreError> {
        let before = EulerTopologyCounts::from_brep(self);
        let mut candidate = self.clone();
        let result = candidate.apply_mev_at_vertex(vertex, loop_, position)?;
        {
            let hes: Vec<crate::topology::HalfEdgeHandle> =
                [result.half_edge, result.half_edge_twin].to_vec();
            let vs: Vec<crate::topology::VertexHandle> = [vertex, result.vertex].to_vec();
            let before = crate::euler::contract::link_defects(self, &hes, &vs);
            crate::euler::contract::verify_links(
                &candidate,
                crate::error::TopologyOperation::Mev,
                &before,
                &hes,
                &vs,
            )?;
        }
        candidate.verify_mev_postconditions(
            crate::error::TopologyOperation::Mev,
            before,
            result,
            loop_,
        )?;
        *self = candidate;
        Ok(result)
    }

    pub(crate) fn apply_mev_at_vertex(
        &mut self,
        vertex: VertexHandle,
        loop_: LoopHandle,
        position: Point3,
    ) -> Result<MevResult, CoreError> {
        if !self.vertices.contains_key(vertex) {
            return Err(CoreError::InvalidHandle("vertex handle is invalid".into()));
        }
        let loop_data = self
            .loops
            .get(loop_)
            .ok_or_else(|| CoreError::InvalidHandle("loop handle is invalid".into()))?;

        // Precondition: loop has no half-edges.
        if self.half_edges.contains_key(loop_data.half_edge) {
            return Err(CoreError::PreconditionFailed(
                "loop already has half-edges".into(),
            ));
        }
        // A loop of no fins names its lone vertex: the edge leaves it.
        if let Some(lone) = loop_data.vertex
            && lone != vertex
        {
            return Err(CoreError::PreconditionFailed(format!(
                "the empty loop stands at {lone:?}, not {vertex:?}"
            )));
        }

        // Create the new vertex.
        let new_vertex = self.vertices.insert(Vertex {
            position,
            outgoing: Default::default(),
            name: None,
            tolerance: None,
        });

        // Create the edge.
        let edge = self.insert_edge_tracked(Edge {
            half_edge: Default::default(),
            curve: None,
            name: None,
            tolerance: None,
            canonical: Default::default(),
            role: Default::default(),
        });

        // Create half-edges with placeholder handles; we'll patch after insertion.
        let he = self.half_edges.insert(HalfEdge {
            origin: vertex,
            ring: RadialLinks::alone(),
            next: Default::default(),
            prev: Default::default(),
            edge,
            loop_,
            pcurve: None,
        });

        let he_twin = self.half_edges.insert(HalfEdge {
            origin: new_vertex,
            ring: RadialLinks::pair(he),
            next: he,
            prev: he,
            edge,
            loop_,
            pcurve: None,
        });

        // Patch he to point to its twin.
        let he_data = &mut self.half_edges.at(he);
        he_data.set_mate(he_twin);
        he_data.next = he_twin;
        he_data.prev = he_twin;

        // Update loop to point to the new half-edge; it has fins now.
        self.loops.at(loop_).half_edge = he;
        self.loops.at(loop_).vertex = None;

        // Update edge to point to he.
        self.edges.at(edge).half_edge = he;

        // Update vertex outgoing pointers.
        self.vertices.at(vertex).outgoing = he;
        self.vertices.at(new_vertex).outgoing = he_twin;

        Ok(MevResult {
            vertex: new_vertex,
            edge,
            half_edge: he,
            half_edge_twin: he_twin,
        })
    }

    /// Make Edge, Vertex — general case that splices a new spur edge into an existing loop.
    ///
    /// Creates a new vertex at `position` and an edge from `origin(half_edge)` to it.
    /// The new half-edge pair is spliced before `half_edge` in the loop traversal.
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if the half-edge handle is invalid.
    #[track_caller]
    pub fn mev(
        &mut self,
        half_edge: HalfEdgeHandle,
        position: Point3,
    ) -> Result<MevResult, CoreError> {
        let target_loop = self
            .half_edges
            .get(half_edge)
            .ok_or_else(|| CoreError::InvalidHandle("half_edge handle is invalid".into()))?
            .loop_;
        let before = EulerTopologyCounts::from_brep(self);
        let mut candidate = self.clone();
        let result = candidate.apply_mev(half_edge, position)?;
        {
            let hes: Vec<crate::topology::HalfEdgeHandle> =
                [half_edge, result.half_edge, result.half_edge_twin].to_vec();
            let vs: Vec<crate::topology::VertexHandle> = [result.vertex].to_vec();
            let before = crate::euler::contract::link_defects(self, &hes, &vs);
            crate::euler::contract::verify_links(
                &candidate,
                crate::error::TopologyOperation::Mev,
                &before,
                &hes,
                &vs,
            )?;
        }
        candidate.verify_mev_postconditions(
            crate::error::TopologyOperation::Mev,
            before,
            result,
            target_loop,
        )?;
        *self = candidate;
        Ok(result)
    }

    /// [`BRep::mev`] unverified, for compound operators (extrude).
    #[track_caller]
    pub(crate) fn apply_mev(
        &mut self,
        half_edge: HalfEdgeHandle,
        position: Point3,
    ) -> Result<MevResult, CoreError> {
        let he_data = self
            .half_edges
            .get(half_edge)
            .ok_or_else(|| CoreError::InvalidHandle("half_edge handle is invalid".into()))?;

        let existing_vertex = he_data.origin;
        let the_loop = he_data.loop_;
        let old_prev = he_data.prev;

        // Create the new vertex.
        let new_vertex = self.vertices.insert(Vertex {
            position,
            outgoing: Default::default(),
            name: None,
            tolerance: None,
        });

        // Create the edge.
        let edge = self.insert_edge_tracked(Edge {
            half_edge: Default::default(),
            curve: None,
            name: None,
            tolerance: None,
            canonical: Default::default(),
            role: Default::default(),
        });

        // Create he_out: existing_vertex -> new_vertex
        let he_out = self.half_edges.insert(HalfEdge {
            origin: existing_vertex,
            ring: RadialLinks::alone(),
            next: Default::default(),
            prev: old_prev,
            edge,
            loop_: the_loop,
            pcurve: None,
        });

        // Create he_in: new_vertex -> existing_vertex
        let he_in = self.half_edges.insert(HalfEdge {
            origin: new_vertex,
            ring: RadialLinks::pair(he_out),
            next: half_edge,
            prev: he_out,
            edge,
            loop_: the_loop,
            pcurve: None,
        });

        // Patch he_out.
        let he_out_data = &mut self.half_edges.at(he_out);
        he_out_data.set_mate(he_in);
        he_out_data.next = he_in;

        // Splice into loop: old_prev.next = he_out
        self.half_edges.at(old_prev).next = he_out;

        // half_edge.prev = he_in
        self.half_edges.at(half_edge).prev = he_in;

        // Update edge.
        self.edges.at(edge).half_edge = he_out;

        // Update new vertex outgoing.
        self.vertices.at(new_vertex).outgoing = he_in;

        Ok(MevResult {
            vertex: new_vertex,
            edge,
            half_edge: he_out,
            half_edge_twin: he_in,
        })
    }

    /// Kill Edge, Vertex — inverse of mev.
    ///
    /// Removes the edge identified by `half_edge` and the destination vertex
    /// (the vertex at `twin.origin`), which must have valence 1.
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if the half-edge handle is invalid.
    /// - [`CoreError::PreconditionFailed`] if the destination vertex has valence > 1.
    pub fn kev(&mut self, half_edge: HalfEdgeHandle) -> Result<KevResult, CoreError> {
        let before = EulerTopologyCounts::from_brep(self);
        let mut candidate = self.clone();
        let result = candidate.apply_kev(half_edge)?;
        {
            let hes: Vec<crate::topology::HalfEdgeHandle> =
                crate::euler::contract::loop_seeds(&candidate, &[result.loop_]).to_vec();
            let vs: Vec<crate::topology::VertexHandle> = [].to_vec();
            let before = crate::euler::contract::link_defects(self, &hes, &vs);
            crate::euler::contract::verify_links(
                &candidate,
                crate::error::TopologyOperation::Kev,
                &before,
                &hes,
                &vs,
            )?;
        }
        candidate.verify_kev_postconditions(before, result)?;
        *self = candidate;
        Ok(result)
    }

    fn apply_kev(&mut self, half_edge: HalfEdgeHandle) -> Result<KevResult, CoreError> {
        let he_data = self
            .half_edges
            .get(half_edge)
            .ok_or_else(|| CoreError::InvalidHandle("half_edge handle is invalid".into()))?;

        let he_twin_handle = self.require_mate(half_edge)?;
        let edge_handle = he_data.edge;
        let he_prev = he_data.prev;
        let the_loop = he_data.loop_;

        let twin_data = self
            .half_edges
            .get(he_twin_handle)
            .ok_or_else(|| CoreError::InvalidHandle("twin half_edge handle is invalid".into()))?;

        let dest_vertex = twin_data.origin;
        let twin_next = twin_data.next;
        let is_last_edge = he_prev == he_twin_handle && twin_next == half_edge;
        if !is_last_edge
            && (he_data.next != he_twin_handle
                || twin_data.prev != half_edge
                || he_prev == he_twin_handle
                || twin_next == half_edge)
        {
            return Err(CoreError::PreconditionFailed(
                "kev requires an MEV spur: half_edge must be immediately followed by its twin"
                    .into(),
            ));
        }

        // Validate that dest_vertex has valence 1: the only outgoing half-edge
        // from dest_vertex should be he_twin, and it should loop back (next == half_edge
        // means there's only the twin going out and coming back, so valence 1).
        // More precisely: count half-edges originating from dest_vertex.
        let valence = self
            .half_edges
            .values()
            .filter(|he| he.origin == dest_vertex)
            .count();

        if valence != 1 {
            return Err(CoreError::PreconditionFailed(format!(
                "destination vertex has valence {valence}, expected 1"
            )));
        }

        if is_last_edge {
            // The loop becomes empty again, standing at the surviving
            // vertex.
            self.loops.at(the_loop).half_edge = Default::default();
            // Reset the surviving vertex's outgoing.
            let surviving_vertex = he_data.origin;
            self.loops.at(the_loop).vertex = Some(surviving_vertex);
            self.vertices.at(surviving_vertex).outgoing = Default::default();
        } else {
            // Unsplice: he_prev.next = twin_next, twin_next.prev = he_prev
            self.half_edges.at(he_prev).next = twin_next;
            self.half_edges.at(twin_next).prev = he_prev;

            // If the loop's half_edge was one of the removed ones, update it.
            let loop_he = self.loops[the_loop].half_edge;
            if loop_he == half_edge || loop_he == he_twin_handle {
                self.loops.at(the_loop).half_edge = twin_next;
            }
        }

        // Remove entities. The surviving source vertex's outgoing may
        // have pointed at the removed spur half-edge — re-anchor it to
        // a live half-edge (the unspliced `twin_next` qualifies).
        self.remove_half_edge_reanchored(half_edge);
        self.remove_half_edge_reanchored(he_twin_handle);
        self.edges.remove(edge_handle);
        self.vertices.remove(dest_vertex);

        Ok(KevResult {
            vertex: dest_vertex,
            edge: edge_handle,
            half_edge,
            half_edge_twin: he_twin_handle,
            loop_: the_loop,
        })
    }
}

#[cfg(test)]
#[path = "mev_tests.rs"]
mod tests;
