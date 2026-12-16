//! The entities a finding or an unmeasured pass names: for selection
//! highlighting in a UI and for targeting repairs.

use serde::{Deserialize, Serialize};

use crate::topology::{
    EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, ShellHandle, VertexHandle,
};

/// Reference to one or more affected topological entities.
///
/// Used by UI for selection highlighting and by repair for targeting.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum EntityRef {
    /// A single vertex.
    Vertex(VertexHandle),
    /// A single edge.
    Edge(EdgeHandle),
    /// A single half-edge.
    HalfEdge(HalfEdgeHandle),
    /// A single face.
    Face(FaceHandle),
    /// A single loop.
    Loop(LoopHandle),
    /// A single shell.
    Shell(ShellHandle),
    /// A pair of edges (e.g., a gap between two edges).
    EdgePair(EdgeHandle, EdgeHandle),
    /// A pair of faces (e.g., self-intersection between two faces).
    FacePair(FaceHandle, FaceHandle),
    /// An edge as it lies on one of its faces (a check of the pairing).
    EdgeOnFace(EdgeHandle, FaceHandle),
}
