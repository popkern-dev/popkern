//! Document-level attributes: the length unit and the naming scheme,
//! and what loading a document reported.
//!
//! A document has no build tolerance (FD3): the kernel works at one
//! resolution, so a document rebuilds the same body anywhere. One saved
//! with a tolerance loads with it ignored and reported
//! ([`DocumentWarning::ToleranceIgnored`]).

use crate::FeatureTree;
use crate::error::ReplayError;
use crate::replay_report::ReplayResult;

impl FeatureTree {
    /// What loading this document reported (nothing for a tree built
    /// in this session).
    pub fn load_warnings(&self) -> &[DocumentWarning] {
        &self.load_warnings
    }

    /// The length unit the document's literals were authored in, if
    /// recorded. Every stored length is SI (metres) whatever it is; the
    /// unit says how a skin reads and writes them.
    pub fn length_unit(&self) -> Option<crate::unit::Unit> {
        self.length_unit
    }

    /// Record the length unit the document's literals are authored in.
    /// Geometry is untouched, so nothing replays.
    pub fn set_length_unit(&mut self, unit: crate::unit::Unit) {
        self.length_unit = Some(unit);
    }

    /// Replay the whole tree (as [`replay`](Self::replay)).
    ///
    /// # Errors
    ///
    /// As [`replay`](Self::replay).
    pub fn replay_document(&mut self) -> Result<ReplayResult, ReplayError> {
        self.replay()
    }
}

/// Something a loaded document held that the kernel no longer reads.
#[derive(Debug, Clone, PartialEq)]
pub enum DocumentWarning {
    /// The document was saved with a build tolerance (its linear value,
    /// `stored`): ignored, the kernel builds at its one resolution.
    ToleranceIgnored {
        /// The stored linear tolerance.
        stored: f64,
    },
}
