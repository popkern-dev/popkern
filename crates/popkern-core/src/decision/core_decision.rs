//! Decisions made in popkern-core.

use super::{DecisionDetail, DecisionKind};

/// A decision made in popkern-core: one variant per site.
#[derive(Debug, Clone, PartialEq)]
pub enum CoreDecision {
    /// A scope reached [`super::SCOPE_CAP`] records: `dropped` more were
    /// counted and not kept, the first of them from `site`.
    ScopeCapped {
        /// The site of the first record past the cap.
        site: &'static str,
        /// How many records were counted and not kept.
        dropped: usize,
    },
}

impl DecisionDetail for CoreDecision {
    fn site(&self) -> &'static str {
        match self {
            Self::ScopeCapped { .. } => "DecisionScopeCapped",
        }
    }

    fn kind(&self) -> DecisionKind {
        match self {
            Self::ScopeCapped { .. } => DecisionKind::Capped,
        }
    }

    fn render(&self) -> String {
        match self {
            Self::ScopeCapped { site, dropped } => {
                format!("DecisionScopeCapped {site} dropped {dropped}")
            }
        }
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
