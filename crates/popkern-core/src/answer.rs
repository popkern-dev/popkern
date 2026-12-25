//! Answers a decision may not have: [`Answer`].
//!
//! A geometric question is sometimes not decided by its evidence (rays
//! that disagree, a point as near one end of an edge as the other). The
//! function asked says so by returning [`Answer::Undecided`] with its
//! reason, and the caller does one of four things, each visible where it
//! is done:
//!
//! 1. asks a stronger test ([`Answer::or_ask`]);
//! 2. passes the unknown on (returns the `Answer`, or
//!    [`Answer::map`]s it);
//! 3. declines with a typed error ([`Answer::or_decline`]);
//! 4. assumes a value on purpose ([`Answer::assume`]), under a name of
//!    the assumption register.
//!
//! There is no `unwrap_or`: a silent default is the defect this type
//! exists to stop. Missing data (a face with no surface, an unknown
//! handle) is not an undecided question: it stays an error, or `None`.
//!
//! ```
//! use popkern_core::answer::{Answer, UndecidedReason};
//!
//! fn nearer_the_start(to_start: f64, to_end: f64) -> Answer<bool> {
//!     if to_start == to_end {
//!         return Answer::Undecided(UndecidedReason::EndsAlike { gap: 0.0 });
//!     }
//!     Answer::Known(to_start < to_end)
//! }
//!
//! assert_eq!(nearer_the_start(0.0, 1.0), Answer::Known(true));
//! // A closed edge's ends are one point: ask what does decide.
//! let sense = nearer_the_start(0.0, 0.0).or_ask(|_| Answer::Known(false));
//! assert_eq!(sense, Answer::Known(false));
//! ```

use crate::decision::{self, CoreDecision};

/// Why the evidence did not decide a question.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum UndecidedReason {
    /// A point lies as near one end of a curve as the other (a closed
    /// edge, whose ends are one point).
    EndsAlike {
        /// How much nearer one end is.
        gap: f64,
    },
    /// A point's winding number about a set of faces did not settle on a
    /// whole number: the point is on a face, or the faces do not close.
    WindingUnsettled {
        /// The last sum; `None` when the first already took too many cells.
        winding: Option<f64>,
    },
    /// Rays cast from a point disagree on whether a solid holds it, or
    /// none was conclusive (no votes), and nothing stronger decided.
    RaysUndecided {
        /// Rays saying inside.
        inside: u32,
        /// Rays saying outside.
        outside: u32,
    },
    /// A point just off a face on either side reads alike against the
    /// body, or the face's outline winds round nothing, so neither side is
    /// known to be its material.
    SidesAlike,
    /// A point on a face's surface, where the face's trims do not say
    /// whether the face reaches it (an edge without a pcurve).
    TrimUntold,
    /// A value stands closer to its limit than the arithmetic tells
    /// ([`crate::geometry::close_call`]), or is not a number at all.
    WithinRounding {
        /// The value less the limit, as plain floats read it.
        gap: f64,
    },
}

impl std::fmt::Display for UndecidedReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EndsAlike { gap } => write!(f, "both ends alike within {gap:e}"),
            Self::WindingUnsettled { winding: Some(w) } => {
                write!(f, "winding number {w:.3} is not whole")
            }
            Self::WindingUnsettled { winding: None } => {
                write!(f, "the winding number takes too many cells to sum")
            }
            Self::RaysUndecided { inside, outside } => {
                write!(f, "{inside} rays say inside and {outside} outside")
            }
            Self::SidesAlike => write!(f, "both sides of the face read alike"),
            Self::TrimUntold => write!(f, "the face's trims do not say whether it reaches there"),
            Self::WithinRounding { gap } => {
                write!(
                    f,
                    "{gap:e} from the limit, within the arithmetic's rounding"
                )
            }
        }
    }
}

/// A deliberate assumption's name, an entry of the assumption register
/// (`tools/structural-tests/assumption_register.txt`, which holds why it
/// cannot change a shape). Declared as a constant beside its use, so a
/// search for `Assumption::registered` lists every one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Assumption(&'static str);

impl Assumption {
    /// The assumption registered as `name`.
    pub const fn registered(name: &'static str) -> Self {
        Self(name)
    }

    /// Its name in the register.
    pub const fn name(self) -> &'static str {
        self.0
    }
}

/// The answer to a question its evidence may not decide.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use = "an undecided answer must be asked again, passed on, declined or assumed"]
pub enum Answer<T> {
    /// The evidence decides.
    Known(T),
    /// The evidence does not decide.
    Undecided(UndecidedReason),
}

impl<T> Answer<T> {
    /// This answer, or the one a stronger test gives when it is
    /// undecided.
    pub fn or_ask(self, stronger: impl FnOnce(UndecidedReason) -> Answer<T>) -> Self {
        match self {
            Self::Known(value) => Self::Known(value),
            Self::Undecided(reason) => stronger(reason),
        }
    }

    /// The value, or the caller's typed error for the undecided reason,
    /// which is recorded ([`CoreDecision::AnswerUndecided`]).
    ///
    /// # Errors
    ///
    /// `error` of the reason when the answer is undecided.
    pub fn or_decline<E>(self, error: impl FnOnce(UndecidedReason) -> E) -> Result<T, E> {
        match self {
            Self::Known(value) => Ok(value),
            Self::Undecided(reason) => {
                decision::emit(CoreDecision::AnswerUndecided { reason });
                Err(error(reason))
            }
        }
    }

    /// The value, or `value` under a registered assumption, recorded
    /// each time it is used ([`CoreDecision::Assumed`]). Only for a
    /// choice that cannot change the shape: a direction, a material side
    /// or inside/outside is decided by a stronger test or declined.
    pub fn assume(self, value: T, why: Assumption) -> T {
        match self {
            Self::Known(known) => known,
            Self::Undecided(reason) => {
                decision::emit(CoreDecision::Assumed { why, reason });
                value
            }
        }
    }

    /// The known value mapped; an undecided answer stays undecided.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Answer<U> {
        match self {
            Self::Known(value) => Answer::Known(f(value)),
            Self::Undecided(reason) => Answer::Undecided(reason),
        }
    }

    /// The value if known. For a caller that passes the unknown on as an
    /// absence (`?` in a function returning `Option`); a default applied
    /// to it is a collapse the audit table counts.
    pub fn known(self) -> Option<T> {
        match self {
            Self::Known(value) => Some(value),
            Self::Undecided(_) => None,
        }
    }
}

#[cfg(test)]
#[path = "answer_tests.rs"]
mod tests;
