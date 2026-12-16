//! Structured record of the chart walk → 3D-Newell walk fallback.
//!
//! Each face of a cellular boolean is walked on its parameter chart
//! (`merge::walk::chart_subdivision`); when the chart substrate cannot
//! be built (a seam balance it cannot close, an orbit collision) the
//! face walks on the 3D-Newell walker instead. The reasons used to
//! surface only when the boolean then FAILED; a served boolean dropped
//! them, so a fallback that happened to serve correctly was invisible
//! and its removal untestable (PK-750: a rod wall whose seam a cut line
//! took over walked on the fallback with every gate green).
//!
//! Each fallback is a decision record
//! ([`crate::decision::BoolDecision::ChartWalkFallback`], read from a
//! caller's log with `BoolDecision::chart_walk_fallbacks`).

use crate::merge::graph::Operand;
pub use crate::merge::walk::chart_subdivision::SubdivisionIssue;

/// Why the chart substrate declined a face.
#[derive(Debug, Clone, PartialEq)]
pub enum ChartWalkFallbackReason {
    /// The walk's orbits collided in the chart.
    OrbitCollision,
    /// The chart subdivision has structural defects.
    Subdivision(Vec<SubdivisionIssue>),
}

impl std::fmt::Display for ChartWalkFallbackReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::OrbitCollision => f.write_str("chart orbit collision"),
            Self::Subdivision(issues) => {
                for (i, issue) in issues.iter().enumerate() {
                    if i > 0 {
                        f.write_str("; ")?;
                    }
                    write!(f, "{issue}")?;
                }
                Ok(())
            }
        }
    }
}

/// One face that walked on the 3D-Newell fallback.
#[derive(Debug, Clone, PartialEq)]
pub struct ChartWalkFallbackEvent {
    /// Whether the face belongs to the first operand (else the second).
    pub operand_a: bool,
    /// The face, in its operand's BRep.
    pub face: popkern_core::topology::FaceHandle,
    /// Why the chart substrate declined.
    pub reason: ChartWalkFallbackReason,
}

/// Record one face's chart-walk fallback as a decision.
pub(crate) fn record_chart_walk_fallback(
    face: &crate::merge::graph::FaceRef,
    reason: ChartWalkFallbackReason,
) {
    popkern_core::decision::emit(crate::decision::BoolDecision::ChartWalkFallback(
        ChartWalkFallbackEvent {
            operand_a: face.operand == Operand::A,
            face: face.face,
            reason,
        },
    ));
}
