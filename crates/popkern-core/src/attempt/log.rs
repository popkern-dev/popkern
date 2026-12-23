//! What one climb tried ([`AttemptLog`]).

use std::fmt;
use std::sync::Arc;

use crate::decision::DecisionDetail;

/// Why an attempt ended as it did, typed: an error, or an enum of the
/// owning crate.
pub trait AttemptEvidence: fmt::Debug + fmt::Display + Send + Sync + 'static {
    /// The evidence as `Any`, for typed access ([`Evidence::as_type`]).
    fn as_any(&self) -> &dyn std::any::Any;
}

impl<T: fmt::Debug + fmt::Display + Send + Sync + 'static> AttemptEvidence for T {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// The evidence an attempt closed with.
#[derive(Debug, Clone)]
pub enum Evidence {
    /// A typed reason.
    Reason(Arc<dyn AttemptEvidence>),
    /// The decision the decline was recorded as (its catalogued line is
    /// written from this same value).
    Decision(Arc<dyn DecisionDetail>),
    /// A test forced the rung to decline.
    Forced,
}

impl Evidence {
    /// The evidence as `T`, when it is a reason of that type.
    pub fn as_type<T: 'static>(&self) -> Option<&T> {
        match self {
            Self::Reason(r) => (**r).as_any().downcast_ref::<T>(),
            Self::Decision(d) => (**d).as_any().downcast_ref::<T>(),
            Self::Forced => None,
        }
    }
}

impl fmt::Display for Evidence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Reason(r) => write!(f, "{r}"),
            Self::Decision(d) => write!(f, "{}", d.render()),
            Self::Forced => write!(f, "forced by a test"),
        }
    }
}

/// How one attempt ended.
#[derive(Debug, Clone)]
pub enum AttemptOutcome {
    /// It served.
    Served,
    /// It settled the question with an error: no later rung runs.
    Answered(Evidence),
    /// It could not; the next rung may.
    Declined(Evidence),
    /// It built a result that a better one replaced.
    Beaten,
    /// It was in the list and did not apply here.
    Skipped(&'static str),
    /// It was dropped without an outcome: an early return past the climb,
    /// which is a bug.
    Abandoned,
}

impl fmt::Display for AttemptOutcome {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Served => write!(f, "served"),
            Self::Answered(e) => write!(f, "answered ({e})"),
            Self::Declined(e) => write!(f, "declined ({e})"),
            Self::Beaten => write!(f, "beaten"),
            Self::Skipped(why) => write!(f, "skipped ({why})"),
            Self::Abandoned => write!(f, "abandoned"),
        }
    }
}

/// One attempt of one rung.
#[derive(Debug, Clone)]
pub struct Attempt {
    /// The rung's name ([`super::Rung::name`]).
    pub rung: &'static str,
    /// How it ended.
    pub outcome: AttemptOutcome,
}

/// One climb: a ladder's attempts, in order.
#[derive(Debug, Clone)]
pub struct AttemptLog {
    /// The ladder ([`super::Rung::LADDER`]).
    pub ladder: &'static str,
    /// The crate that declares it ([`super::Rung::OWNER`]).
    pub owner: &'static str,
    /// Whether its rungs answer alike ([`super::Rung::EQUAL`]).
    pub equal: bool,
    /// Its attempts.
    pub attempts: Vec<Attempt>,
}

impl AttemptLog {
    /// The rung that served, or `None` when none did.
    pub fn served(&self) -> Option<&'static str> {
        self.attempts
            .iter()
            .find(|a| matches!(a.outcome, AttemptOutcome::Served))
            .map(|a| a.rung)
    }

    /// The first rung that applied and did not serve: what the served
    /// one stands in for.
    pub fn first_choice(&self) -> Option<&'static str> {
        self.attempts
            .iter()
            .find(|a| {
                !matches!(
                    a.outcome,
                    AttemptOutcome::Served | AttemptOutcome::Skipped(_)
                )
            })
            .map(|a| a.rung)
    }

    /// Each attempt that did not serve and why, `; ` between them.
    pub fn reasons(&self) -> String {
        self.attempts
            .iter()
            .filter(|a| !matches!(a.outcome, AttemptOutcome::Served))
            .map(|a| format!("{} {}", a.rung, a.outcome))
            .collect::<Vec<_>>()
            .join("; ")
    }

    /// Whether the climb says anything: an attempt declined, was beaten
    /// or was abandoned. One settled at its first try is ordinary work,
    /// and a skipped rung was not tried.
    pub(super) fn worth_recording(&self) -> bool {
        self.attempts.iter().any(|a| {
            matches!(
                a.outcome,
                AttemptOutcome::Declined(_) | AttemptOutcome::Beaten | AttemptOutcome::Abandoned
            )
        })
    }
}

/// Two climbs are alike when their attempts ended alike, as their record
/// reads.
impl PartialEq for AttemptLog {
    fn eq(&self, other: &Self) -> bool {
        self.owner == other.owner && self.to_string() == other.to_string()
    }
}

impl fmt::Display for AttemptLog {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: ", self.ladder)?;
        for (i, a) in self.attempts.iter().enumerate() {
            if i > 0 {
                write!(f, "; ")?;
            }
            write!(f, "{} {}", a.rung, a.outcome)?;
        }
        Ok(())
    }
}
