//! Decisions made in popkern-core.

use super::{DecisionDetail, DecisionKind};
use crate::answer::{Assumption, UndecidedReason};
use crate::attempt::AttemptLog;
use crate::precision::EntityHandle;
use crate::topology::radial_order::RadialOrderDecline;

/// A decision made in popkern-core: one variant per site.
#[derive(Debug, Clone, PartialEq)]
pub enum CoreDecision {
    /// The radial order of an edge's fins kept a tie through the ladder
    /// (`RadialOrderDecline::Ambiguous`).
    RadialOrderAmbiguous {
        /// The fins still tied.
        fins: Vec<usize>,
        /// The station (fraction of the edge from its start).
        station: f64,
    },
    /// The radial order of an edge's fins changes along it
    /// (`RadialOrderDecline::Inconsistent`).
    RadialOrderInconsistent {
        /// The first station's order and the first that disagrees.
        stations: Vec<(f64, Vec<usize>)>,
    },
    /// A spoke-neighbour pair of a Gregory ring the separation
    /// certificate could not clear (`BoundedRingCrossing::Undecided`).
    RingCrossingUndecided {
        /// The ring pieces.
        pair: (usize, usize),
    },
    /// A surface contact the relative curvature and the ring gaps did
    /// not decide (`SurfaceContactKind::Undecided`).
    ContactUndecided {
        /// Why, as the classifier reports it.
        reason: crate::geometry::intersection::contact_classify::ContactUndecidedReason,
    },
    /// A question declined because its evidence did not decide
    /// ([`crate::answer::Answer::or_decline`]).
    AnswerUndecided {
        /// Why.
        reason: UndecidedReason,
    },
    /// A value taken on purpose where the evidence did not decide
    /// ([`crate::answer::Answer::assume`]).
    Assumed {
        /// The registered assumption.
        why: Assumption,
        /// Why the evidence did not decide.
        reason: UndecidedReason,
    },
    /// A ladder tried more than one rung ([`crate::attempt::Climb`]).
    Climbed(AttemptLog),
    /// A result's entities nothing says the origin of, or whose origin is
    /// no operand's entity: the operation did not say what it did
    /// ([`crate::topology::BRep::answer_for`]).
    HistoryUnstated {
        /// The operation.
        operation: &'static str,
        /// The entities.
        entities: Vec<EntityHandle>,
    },
    /// A scope reached [`super::SCOPE_CAP`] records: `dropped` more were
    /// counted and not kept, the first of them from `site`.
    ScopeCapped {
        /// The site of the first record past the cap.
        site: &'static str,
        /// How many records were counted and not kept.
        dropped: usize,
    },
}

impl CoreDecision {
    /// The undecided outcome a radial-order decline is, if it is one
    /// (a face that cannot be evaluated is an error, not undecided).
    pub fn of_radial_order(decline: &RadialOrderDecline) -> Option<Self> {
        match decline {
            RadialOrderDecline::Ambiguous { fins, station, .. } => {
                Some(Self::RadialOrderAmbiguous {
                    fins: fins.clone(),
                    station: *station,
                })
            }
            RadialOrderDecline::Inconsistent { stations } => Some(Self::RadialOrderInconsistent {
                stations: stations.clone(),
            }),
            _ => None,
        }
    }
}

impl DecisionDetail for CoreDecision {
    fn site(&self) -> &'static str {
        match self {
            Self::Climbed(_) => "Climb",
            Self::ScopeCapped { .. } => "DecisionScopeCapped",
            Self::HistoryUnstated { .. } => "HistoryUnstated",
            Self::RadialOrderAmbiguous { .. } => "RadialOrderDecline::Ambiguous",
            Self::RadialOrderInconsistent { .. } => "RadialOrderDecline::Inconsistent",
            Self::RingCrossingUndecided { .. } => "BoundedRingCrossing::Undecided",
            Self::AnswerUndecided { .. } => "Answer::Undecided",
            Self::Assumed { .. } => "Assumed",
            Self::ContactUndecided { .. } => "SurfaceContactKind::Undecided",
        }
    }

    fn kind(&self) -> DecisionKind {
        match self {
            Self::Climbed(_) => DecisionKind::Climbed,
            Self::ScopeCapped { .. } => DecisionKind::Capped,
            Self::HistoryUnstated { .. } => DecisionKind::Observed,
            Self::Assumed { .. } => DecisionKind::Assumed,
            Self::RadialOrderAmbiguous { .. }
            | Self::RadialOrderInconsistent { .. }
            | Self::RingCrossingUndecided { .. }
            | Self::AnswerUndecided { .. }
            | Self::ContactUndecided { .. } => DecisionKind::Undecided,
        }
    }

    fn render(&self) -> String {
        match self {
            Self::Climbed(log) => format!("Climb {log}"),
            Self::HistoryUnstated {
                operation,
                entities,
            } => format!(
                "HistoryUnstated {operation} {} {:?}",
                entities.len(),
                entities.first()
            ),
            Self::ScopeCapped { site, dropped } => {
                format!("DecisionScopeCapped {site} dropped {dropped}")
            }
            Self::RadialOrderAmbiguous { fins, station } => {
                format!("Undecided {} fins {fins:?} at {station}", self.site())
            }
            Self::RadialOrderInconsistent { stations } => {
                format!("Undecided {} {stations:?}", self.site())
            }
            Self::RingCrossingUndecided { pair: (a, b) } => {
                format!("Undecided {} pair {a} {b}", self.site())
            }
            Self::AnswerUndecided { reason } => format!("Undecided {} {reason}", self.site()),
            Self::Assumed { why, reason } => format!("Assumed {} ({reason})", why.name()),
            Self::ContactUndecided { reason } => format!("Undecided {} {reason}", self.site()),
        }
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
