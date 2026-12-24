//! Writing a body's entities from outside the tables: one function per
//! change, each recorded by the table it writes ([`EntityTable`]).
//!
//! These are the only way another crate creates, removes, links or names
//! an entity (geometry goes through the edit journal's setters). A stale
//! handle panics, as indexing with one does. They check nothing: an
//! operation that can say what it does as an Euler operator uses that.
//!
//! [`EntityTable`]: super::entity_table::EntityTable

use super::{
    BRep, Edge, EdgeHandle, Face, FaceHandle, HalfEdge, HalfEdgeHandle, Loop, LoopHandle, Region,
    RegionHandle, RegionKind, Shell, ShellHandle, TopologyRole, Vertex, VertexHandle,
};
use crate::naming::NameId;

/// Creation and removal.
impl BRep {
    /// Create a vertex.
    pub fn add_vertex(&mut self, value: Vertex) -> VertexHandle {
        self.vertices.insert(value)
    }

    /// Remove a vertex, its neighbours left as they are; `None` for a
    /// stale handle.
    pub fn take_vertex(&mut self, h: VertexHandle) -> Option<Vertex> {
        self.vertices.remove(h)
    }

    /// Create a fin.
    pub fn add_fin(&mut self, value: HalfEdge) -> HalfEdgeHandle {
        self.half_edges.insert(value)
    }

    /// Create an edge.
    #[track_caller]
    pub fn add_edge(&mut self, value: Edge) -> EdgeHandle {
        self.insert_edge_tracked(value)
    }

    /// Remove an edge, its neighbours left as they are; `None` for a
    /// stale handle.
    pub fn take_edge(&mut self, h: EdgeHandle) -> Option<Edge> {
        self.edges.remove(h)
    }

    /// Create a loop.
    pub fn add_loop(&mut self, value: Loop) -> LoopHandle {
        self.loops.insert(value)
    }

    /// Remove a loop, its neighbours left as they are; `None` for a
    /// stale handle.
    pub fn take_loop(&mut self, h: LoopHandle) -> Option<Loop> {
        self.loops.remove(h)
    }

    /// Create a face.
    pub fn add_face(&mut self, value: Face) -> FaceHandle {
        self.faces.insert(value)
    }

    /// Remove a face, its neighbours left as they are; `None` for a
    /// stale handle.
    pub fn take_face(&mut self, h: FaceHandle) -> Option<Face> {
        self.faces.remove(h)
    }

    /// Create a shell.
    pub fn add_shell(&mut self, value: Shell) -> ShellHandle {
        self.shells.insert(value)
    }

    /// Remove a shell, its neighbours left as they are; `None` for a
    /// stale handle.
    pub fn take_shell(&mut self, h: ShellHandle) -> Option<Shell> {
        self.shells.remove(h)
    }

    /// Create a region.
    pub fn add_region(&mut self, value: Region) -> RegionHandle {
        self.regions.insert(value)
    }

    /// Remove a region, its neighbours left as they are; `None` for a
    /// stale handle.
    pub fn take_region(&mut self, h: RegionHandle) -> Option<Region> {
        self.regions.remove(h)
    }
}

/// Links.
impl BRep {
    /// Set the fin after `h` round its loop.
    #[track_caller]
    pub fn set_fin_next(&mut self, h: HalfEdgeHandle, value: HalfEdgeHandle) {
        self.half_edges.at(h).next = value;
    }

    /// Set the fin before `h` round its loop.
    #[track_caller]
    pub fn set_fin_prev(&mut self, h: HalfEdgeHandle, value: HalfEdgeHandle) {
        self.half_edges.at(h).prev = value;
    }

    /// Set the edge `h` runs along.
    #[track_caller]
    pub fn set_fin_edge(&mut self, h: HalfEdgeHandle, value: EdgeHandle) {
        self.half_edges.at(h).edge = value;
    }

    /// Set the loop `h` belongs to.
    #[track_caller]
    pub fn set_fin_loop(&mut self, h: HalfEdgeHandle, value: LoopHandle) {
        self.half_edges.at(h).loop_ = value;
    }

    /// Pair `h` with `mate` on their edge, `h`'s side only.
    #[track_caller]
    pub fn set_fin_mate(&mut self, h: HalfEdgeHandle, mate: HalfEdgeHandle) {
        self.half_edges.at(h).set_mate(mate);
    }

    /// Leave `h` alone on its edge, its side only.
    #[track_caller]
    pub fn clear_fin_mate(&mut self, h: HalfEdgeHandle) {
        self.half_edges.at(h).clear_mate();
    }

    /// Set the fin the loop `h` is read from.
    #[track_caller]
    pub fn set_loop_start(&mut self, h: LoopHandle, value: HalfEdgeHandle) {
        self.loops.at(h).half_edge = value;
    }

    /// Set the face the loop `h` bounds.
    #[track_caller]
    pub fn set_loop_face(&mut self, h: LoopHandle, value: FaceHandle) {
        self.loops.at(h).face = value;
    }

    /// Set a fin leaving the vertex `h`.
    #[track_caller]
    pub fn set_vertex_outgoing(&mut self, h: VertexHandle, value: HalfEdgeHandle) {
        self.vertices.at(h).outgoing = value;
    }

    /// Set the edge `h`'s canonical fin.
    #[track_caller]
    pub fn set_edge_fin(&mut self, h: EdgeHandle, value: HalfEdgeHandle) {
        self.edges.at(h).half_edge = value;
    }

    /// Set the face `h`'s outer loop.
    #[track_caller]
    pub fn set_face_outer_loop(&mut self, h: FaceHandle, value: LoopHandle) {
        self.faces.at(h).outer_loop = value;
    }

    /// Set the face `h`'s holes.
    #[track_caller]
    pub fn set_face_inner_loops(&mut self, h: FaceHandle, value: Vec<LoopHandle>) {
        self.faces.at(h).inner_loops = value;
    }

    /// Set the region the shell `h` bounds.
    #[track_caller]
    pub fn set_shell_region(&mut self, h: ShellHandle, value: RegionHandle) {
        self.shells.at(h).region = value;
    }

    /// Set whether the region `h` is solid.
    #[track_caller]
    pub fn set_region_kind(&mut self, h: RegionHandle, value: RegionKind) {
        self.regions.at(h).kind = value;
    }

    /// Give the face `h` one more hole.
    #[track_caller]
    pub fn add_face_inner_loop(&mut self, h: FaceHandle, hole: LoopHandle) {
        self.faces.at(h).inner_loops.push(hole);
    }

    /// Keep the holes of the face `h` that `keep` accepts.
    #[track_caller]
    pub fn retain_face_inner_loops(
        &mut self,
        h: FaceHandle,
        keep: impl FnMut(&LoopHandle) -> bool,
    ) {
        self.faces.at(h).inner_loops.retain(keep);
    }
}

/// Names and roles.
impl BRep {
    /// Set the vertex `h`'s stable name.
    #[track_caller]
    pub fn set_vertex_name(&mut self, h: VertexHandle, value: Option<NameId>) {
        self.vertices.at(h).name = value;
    }

    /// Set the edge `h`'s stable name.
    #[track_caller]
    pub fn set_edge_name(&mut self, h: EdgeHandle, value: Option<NameId>) {
        self.edges.at(h).name = value;
    }

    /// Set the face `h`'s stable name.
    #[track_caller]
    pub fn set_face_name(&mut self, h: FaceHandle, value: Option<NameId>) {
        self.faces.at(h).name = value;
    }

    /// Set the edge `h`'s role.
    #[track_caller]
    pub fn set_edge_role(&mut self, h: EdgeHandle, value: TopologyRole) {
        self.edges.at(h).role = value;
    }

    /// Set the face `h`'s role.
    #[track_caller]
    pub fn set_face_role(&mut self, h: FaceHandle, value: TopologyRole) {
        self.faces.at(h).role = value;
    }
}

/// Whole records.
impl BRep {
    /// Point every vertex whose outgoing fin is gone at one that leaves
    /// it, or at none.
    pub fn repoint_stale_outgoing(&mut self) {
        let leaving: popkern_math::hash::FastHashMap<VertexHandle, HalfEdgeHandle> = self
            .half_edges
            .iter()
            .map(|(h, he)| (he.origin, h))
            .collect();
        let stale: Vec<VertexHandle> = self
            .vertices
            .iter()
            .filter(|(_, v)| !self.half_edges.contains_key(v.outgoing))
            .map(|(h, _)| h)
            .collect();
        for v in stale {
            self.vertices.at(v).outgoing = leaving.get(&v).copied().unwrap_or_default();
        }
    }

    /// Give the vertex `h` the name and tolerance of `source`, the
    /// vertex it is a copy of.
    #[track_caller]
    pub fn copy_vertex_records(&mut self, h: VertexHandle, source: &Vertex) {
        let vertex = self.vertices.at(h);
        vertex.name = source.name;
        vertex.tolerance = source.tolerance;
    }

    /// Give the edge `h` the name, tolerance, form and role of `source`,
    /// the edge it is a copy of.
    #[track_caller]
    pub fn copy_edge_records(&mut self, h: EdgeHandle, source: &Edge) {
        let edge = self.edges.at(h);
        edge.name = source.name;
        edge.tolerance = source.tolerance;
        edge.canonical = source.canonical;
        edge.role = source.role;
    }

    /// Give the face `h` the name, tolerance and role of `source`, the
    /// face it is a copy of.
    #[track_caller]
    pub fn copy_face_records(&mut self, h: FaceHandle, source: &Face) {
        let face = self.faces.at(h);
        face.name = source.name;
        face.tolerance = source.tolerance;
        face.role = source.role;
    }
}
