//! Decisions made in popkern-bool (`docs/architecture/decision-records.md`):
//! one variant per site, emitted through `popkern_core::decision::emit`.

use popkern_core::decision::{DecisionDetail, DecisionKind};

/// A decision made in popkern-bool.
#[derive(Debug, Clone, PartialEq)]
pub enum BoolDecision {
    /// An operand's relation to the other body was undecided: no
    /// intersection curve, and its probes disagree or all lie on the
    /// boundary (`BoolError::RelationUndecided`).
    RelationUndecided {
        /// The operand whose relation was undecided.
        operand: usize,
        /// Probes cast.
        probes: usize,
        /// Probes inside the other body.
        inside: usize,
        /// Probes outside it.
        outside: usize,
        /// Probes on its boundary.
        on_boundary: usize,
    },
}

impl DecisionDetail for BoolDecision {
    fn site(&self) -> &'static str {
        match self {
            Self::RelationUndecided { .. } => "BoolError::RelationUndecided",
        }
    }

    fn kind(&self) -> DecisionKind {
        match self {
            Self::RelationUndecided { .. } => DecisionKind::Undecided,
        }
    }

    fn render(&self) -> String {
        match self {
            Self::RelationUndecided {
                operand,
                probes,
                inside,
                outside,
                on_boundary,
            } => format!(
                "Undecided {} operand {operand} probes {probes} in {inside} out {outside} on {on_boundary}",
                self.site()
            ),
        }
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
#[path = "decision_tests.rs"]
mod tests;
