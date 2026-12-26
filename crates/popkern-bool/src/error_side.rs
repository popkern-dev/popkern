//! What can be wrong with the two sides of an edge of a result.

/// Why an edge of a result does not lie between two faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum SideFault {
    /// Only one kept face meets the edge: the one across it is missing.
    #[error("an edge has a face on one side only")]
    LeftOver,
    /// Two kept faces want the same side of the edge.
    #[error("two faces want the same side of one edge")]
    TakenTwice,
}
