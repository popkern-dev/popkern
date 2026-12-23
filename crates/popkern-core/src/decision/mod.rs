//! Decision records: what an operation decided, returned to whoever
//! asked (`docs/architecture/decision-records.md`).
//!
//! A hard decision (a fallback taken, a stage declined, an outcome the
//! evidence could not decide) is emitted at the place it is made as a
//! typed [`DecisionDetail`]. Whoever runs an operation collects the
//! decisions it made with [`record`]:
//!
//! ```
//! use popkern_core::decision::{self, DecisionKind};
//!
//! let ((), log) = decision::record(|| {
//!     // ... run an operation ...
//! });
//! assert!(!log
//!     .records()
//!     .iter()
//!     .any(|r| matches!(r.kind, DecisionKind::FellBack { .. })));
//! ```
//!
//! Collection is the caller's choice, never an environment variable's,
//! and no state is shared between threads: a scope is a stack entry on
//! the thread that opened it. Work handed to another thread (a rayon
//! task, a spawned worker) runs in [`capture`], and the thread that
//! handed it off places the logs with [`extend`] in input order, so the
//! records come out in the order a sequential run makes them.
//!
//! The kernel never reads its own records to decide anything: they are
//! written beside the work and returned to the caller, so recording
//! cannot change a result. Each emission is also rendered to the shadow
//! file (`POPKERN_COMPLEX_SHADOW_LOG`) when one is named, line for line
//! as the decision sites wrote it before records existed.

mod core_decision;
mod log;
mod scope;

#[cfg(test)]
#[path = "tests.rs"]
mod tests;

use std::sync::Arc;

pub use core_decision::CoreDecision;
pub use log::DecisionLog;
pub(crate) use scope::{Mark, Span, discard, emit_of_climb, mark};
pub use scope::{Recording, capture, emit, extend, extend_each, record, unscoped_count};

/// The most records one scope holds; past it, emissions are counted
/// ([`DecisionLog::overflow`]) and one [`DecisionKind::Capped`] record
/// closes the log, so memory stays bounded on a pathological input.
pub const SCOPE_CAP: usize = 10_000;

/// What kind of decision a record is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DecisionKind {
    /// A stronger mechanism decided (an answer read from contacts, a
    /// sub-tolerance gap closed, a repair applied).
    Resolved,
    /// The operation declined, or a stage declined and the operation
    /// carried on without it.
    Declined,
    /// A stronger path did not apply and a weaker one was taken.
    FellBack {
        /// The path that did not apply.
        from: &'static str,
        /// The path taken instead.
        to: &'static str,
    },
    /// A ladder tried more than one rung: its attempts, whichever served
    /// ([`crate::attempt::AttemptLog`]).
    Climbed,
    /// A process stopped at a named limit (a budget, a cap).
    Capped,
    /// A process ended at a typed event short of its natural end (an
    /// intersection curve stopping at a pole).
    Terminated,
    /// The evidence did not decide; the site is an entry of the
    /// `Undecided` register (`tools/structural-tests/undecided_register.txt`).
    Undecided,
    /// A value taken on purpose where the evidence did not decide, under
    /// a name of the assumption register
    /// (`tools/structural-tests/assumption_register.txt`); it cannot
    /// change the shape.
    Assumed,
    /// A measurement, not a decision (shadow comparisons, oracle
    /// verdicts, pass counters, discovery statistics).
    Observed,
}

/// The typed content of one decision: one enum per crate, one variant
/// per site, carrying its evidence as data (handles, points, distances,
/// enums), never as formatted text.
///
/// Details hold no `HashMap` or `HashSet` (their iteration order varies
/// between runs), so a rendered line is the same on every run.
pub trait DecisionDetail: std::fmt::Debug + Send + Sync + 'static {
    /// The catalogued site name: the first word of its shadow line,
    /// except for undecided outcomes, whose site is their `Undecided`
    /// register name and whose line reads `Undecided <site> <detail>`.
    fn site(&self) -> &'static str;

    /// What kind of decision this is.
    fn kind(&self) -> DecisionKind;

    /// The shadow line, exactly as the site wrote it. Pure formatting:
    /// it never emits.
    fn render(&self) -> String;

    /// The line without measurements of the run (wall times), so two
    /// runs that decided alike compare equal ([`DecisionLog`]'s
    /// equality). The rendered line unless a detail measures time.
    fn comparable(&self) -> String {
        self.render()
    }

    /// The detail as `Any`, for typed access ([`DecisionLog::details`]).
    fn as_any(&self) -> &dyn std::any::Any;
}

/// One decision, as a scope holds it.
#[derive(Debug, Clone)]
pub struct DecisionRecord {
    /// The catalogued site name ([`DecisionDetail::site`]).
    pub site: &'static str,
    /// What kind of decision it is ([`DecisionDetail::kind`]).
    pub kind: DecisionKind,
    /// The typed content.
    pub detail: Arc<dyn DecisionDetail>,
    /// Whether it was made inside an attempt that did not serve (a rung
    /// that declined, a result a better one replaced): kept for
    /// debugging, and no part of how the result was made.
    pub discarded: bool,
    /// The ladder whose climb made it, when it is a fallback line written
    /// as an attempt closed.
    pub ladder: Option<&'static str>,
}

impl DecisionRecord {
    /// A record of `detail`.
    pub fn new(detail: impl DecisionDetail) -> Self {
        Self::of(Arc::new(detail))
    }

    /// A record of a shared `detail`.
    pub(crate) fn of(detail: Arc<dyn DecisionDetail>) -> Self {
        Self {
            site: detail.site(),
            kind: detail.kind(),
            detail,
            discarded: false,
            ladder: None,
        }
    }

    /// The detail as `D`, when it is one.
    pub fn detail_as<D: DecisionDetail>(&self) -> Option<&D> {
        self.detail.as_any().downcast_ref::<D>()
    }

    /// The shadow line this record renders to.
    pub fn render(&self) -> String {
        self.detail.render()
    }
}
