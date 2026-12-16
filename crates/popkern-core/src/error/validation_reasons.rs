//! Typed reasons carried by validation findings that used to carry a
//! message (FD2 S2: a finding a check or a repair reads is evidence, not
//! text).

use thiserror::Error;

use crate::topology::{
    EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, ShellHandle, VertexHandle,
};
use crate::validation::FaceUvContainment;

/// How a body's topology references something that is not there, or
/// holds what it should not ([`super::ValidationError::DanglingReference`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum DanglingKind {
    /// A half-edge's loop is missing.
    #[error("half-edge {half_edge:?} references missing loop {loop_:?}")]
    MissingLoop {
        /// The half-edge.
        half_edge: HalfEdgeHandle,
        /// The loop it names.
        loop_: LoopHandle,
    },
    /// A half-edge walks a loop whose face is missing.
    #[error("half-edge {half_edge:?} walks loop {loop_:?} whose face {face:?} is missing")]
    MissingFace {
        /// The half-edge.
        half_edge: HalfEdgeHandle,
        /// Its loop.
        loop_: LoopHandle,
        /// The face the loop names.
        face: FaceHandle,
    },
    /// Vertices no half-edge leaves, more than the empty loops account
    /// for (an empty loop's vertex is the only legitimate isolated one).
    #[error(
        "{count} vertex(es) no half-edge leaves (first {first:?}) against {empty_loops} empty loop(s)"
    )]
    UnreachedVertices {
        /// How many.
        count: usize,
        /// The first.
        first: VertexHandle,
        /// Empty loops, each holding one vertex legitimately.
        empty_loops: usize,
    },
    /// A shell holds no face, wire edge or acorn.
    #[error("shell {shell:?} contains no face")]
    EmptyShell {
        /// The shell.
        shell: ShellHandle,
    },
    /// A shell holds an edge that is not a wire edge.
    #[error("shell {shell:?} holds {edge:?}, which is not a wire edge")]
    NotAWireEdge {
        /// The shell.
        shell: ShellHandle,
        /// The edge.
        edge: EdgeHandle,
    },
    /// An acorn shell's vertex is missing.
    #[error("acorn shell {shell:?} holds missing vertex {vertex:?}")]
    MissingAcornVertex {
        /// The shell.
        shell: ShellHandle,
        /// The vertex it names.
        vertex: VertexHandle,
    },
    /// An acorn shell's vertex is reached by an edge.
    #[error("acorn shell {shell:?} holds {vertex:?}, which an edge reaches")]
    ReachedAcornVertex {
        /// The shell.
        shell: ShellHandle,
        /// The vertex.
        vertex: VertexHandle,
    },
    /// A wire edge held by no shell or by several.
    #[error("wire edge {edge:?} is held by {holders} shells, not one")]
    WireEdgeHolders {
        /// The edge.
        edge: EdgeHandle,
        /// How many shells hold it.
        holders: usize,
    },
}

/// Why a vertex loop may not stand where it is: the one rule
/// `make_vertex_loop` and the vertex-loop check read.
#[derive(Debug, Clone, Copy, PartialEq, Error)]
pub enum VertexLoopRefusal {
    /// The loop names no live vertex.
    #[error("names no live vertex")]
    NoVertex,
    /// The loop's face is gone.
    #[error("its face is gone")]
    FaceGone,
    /// The face's surface or trim cannot be read at the point.
    #[error("the face's surface or trim cannot be read there")]
    Unreadable,
    /// The point lies off the face's surface.
    #[error("the point lies {distance:.9e} off the surface (tolerance {tolerance:.3e})")]
    OffSurface {
        /// Its distance from the surface.
        distance: f64,
        /// The tolerance it exceeds.
        tolerance: f64,
    },
    /// The point is not inside the face's trim.
    #[error("the point is {containment:?} the face's trim, not inside it")]
    OutsideTrim {
        /// Where the trim classifier places it.
        containment: FaceUvContainment,
    },
    /// The point lies on the face's boundary within the tolerance.
    #[error("the point lies on the face's boundary within the tolerance")]
    OnBoundary,
}
