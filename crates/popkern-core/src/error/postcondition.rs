//! What a topology operator guarantees after its change, and what broke
//! (FD2 S5, design `check-reports.md` §8).

use thiserror::Error;

use super::ValidationError;
use crate::euler::EulerDelta;

/// A topology operator: the name a postcondition failure carries.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TopologyOperation {
    /// Make vertex, face, shell.
    Mvfs,
    /// Kill vertex, face, shell.
    Kvfs,
    /// Make edge, vertex.
    Mev,
    /// Kill edge, vertex.
    Kev,
    /// Make edge, face.
    Mef,
    /// Kill edge, face.
    Kef,
    /// Kill edge, make ring.
    Kemr,
    /// Make edge, kill ring.
    Mekr,
    /// Kill face, make ring, hole.
    Kfmrh,
    /// Make face, kill ring, hole.
    Mfkrh,
    /// Kill vertex, make ring.
    Kvr,
    /// Kill vertex, edge (merge two edges through a valence-two vertex).
    Kve,
    /// Split a vertex.
    SplitVertex,
    /// Split an edge at a parameter.
    SplitEdge,
    /// Split an edge at a point.
    SplitEdgeAtPoint,
    /// Split a face by a new edge.
    SplitFace,
    /// Extrude a face.
    Extrude,
    /// A cap's boundary ring.
    CapBoundaryRing,
    /// A cap's boundary ring fan.
    CapBoundaryRingFan,
    /// A closed lamina.
    ClosedLamina,
    /// Glue two vertices.
    GlueVertices,
    /// Glue two edges into one ring.
    GlueEdges,
    /// Glue two facing faces.
    GlueFaces,
    /// Make a vertex loop.
    MakeVertexLoop,
    /// Imprint an edge across a face.
    ImprintEdge,
}

/// One broken guarantee.
#[derive(Debug, Clone, Error)]
pub enum PostconditionDefect {
    /// The entity counts moved other than the operator's delta.
    #[error("counts moved by {actual:?}, not {expected:?}")]
    CountDelta {
        /// The documented delta.
        expected: EulerDelta,
        /// The delta measured.
        actual: EulerDelta,
    },
    /// A link the operator wrote is broken (a validation finding, local to
    /// the operator's neighbourhood).
    #[error(transparent)]
    Link(ValidationError),
}
