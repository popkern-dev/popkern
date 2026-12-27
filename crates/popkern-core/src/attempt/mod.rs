//! Fallback ladders: what an operation tries, in what order, and what it
//! tried (`docs/architecture/fallback-ladders.md`).
//!
//! A *ladder* is the ways of answering one question, best first; a
//! *rung* is one of them. A ladder is an enum declared with [`ladder!`],
//! its order a list, and a [`Climb`] goes up it:
//!
//! ```
//! use popkern_core::attempt::Climb;
//!
//! popkern_core::ladder! {
//!     /// How a square root is found.
//!     pub enum RootRung: "square root" {
//!         /// By table.
//!         Table => "table",
//!         /// By iteration.
//!         Newton => "Newton",
//!     }
//! }
//!
//! fn root(x: f64) -> f64 {
//!     let mut climb = Climb::new(&RootRung::ALL);
//!     while let Some(rung) = climb.next_rung() {
//!         match rung {
//!             RootRung::Table if x == 4.0 => {
//!                 climb.served();
//!                 return 2.0;
//!             }
//!             RootRung::Table => climb.declined("not in the table"),
//!             RootRung::Newton => {
//!                 climb.served();
//!                 return x.sqrt();
//!             }
//!         }
//!     }
//!     f64::NAN
//! }
//!
//! let (_, log) = popkern_core::decision::record(|| root(9.0));
//! assert_eq!(
//!     log.rendered(),
//!     ["Climb square root: table declined (not in the table); Newton served"]
//! );
//! ```
//!
//! The list is the only thing that decides order, and the `match` has no
//! wildcard arm, so a new rung does not compile until it is placed and
//! handled. An attempt ends in one named outcome ([`AttemptOutcome`]). A
//! climb with an attempt that declined or was beaten leaves one record
//! ([`AttemptLog`]); one settled at its first try leaves none, so
//! ordinary work writes nothing. Decisions made inside an attempt that did not
//! serve are marked discarded
//! ([`crate::decision::DecisionRecord::discarded`]).
//!
//! A climb decides nothing from its record: the code that climbs holds
//! the outcomes in its hand, and the record is written from them.

mod budget;
mod climb;
mod forced;
mod log;

#[cfg(test)]
#[path = "tests.rs"]
mod tests;

pub use budget::{AttemptsExhausted, Budget};
pub use climb::Climb;
pub(crate) use forced::is_forced;
#[cfg(any(test, feature = "negative-controls"))]
pub use forced::with_forced_decline;
pub use log::{Attempt, AttemptEvidence, AttemptLog, AttemptOutcome, Evidence};

/// The rungs of one ladder: an enum declared with [`ladder!`].
pub trait Rung: Copy + Eq + std::fmt::Debug + Send + Sync + 'static {
    /// The question the ladder answers, as reports name it.
    const LADDER: &'static str;
    /// The crate that declares the ladder.
    const OWNER: &'static str;
    /// Whether every rung answers as well as the first where it applies,
    /// so a later one serving weakens nothing (a quicker way first, the
    /// general one after). Its climbs stay in the log; a feature's report
    /// has no fallback row for them.
    const EQUAL: bool = false;
    /// The rung's name in reports.
    fn name(self) -> &'static str;
}

/// Declare a ladder: an enum of rungs in their order, best first, with
/// the question it answers and each rung's name in reports. The enum
/// gets [`Rung`] and `ALL`, every rung in the declared order; a ladder
/// whose order depends on the request climbs a list made from it. `equal`
/// after the question says no rung is weaker than another
/// ([`Rung::EQUAL`]).
///
/// Every ladder is listed in `tools/structural-tests/ladder_register.txt`
/// (`structural_ladder_register`).
#[macro_export]
macro_rules! ladder {
    (@equal equal) => { true };
    (
        $(#[$meta:meta])*
        $vis:vis enum $name:ident: $question:literal $(, $equal:ident)? {
            $( $(#[$rung_meta:meta])* $rung:ident => $label:literal ),+ $(,)?
        }
    ) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq)]
        $vis enum $name {
            $( $(#[$rung_meta])* $rung, )+
        }

        impl $name {
            /// Every rung, in the ladder's order.
            #[allow(dead_code)] // a ladder climbed by lists of its own
            pub const ALL: [$name; [$($label),+].len()] = [$($name::$rung),+];
        }

        impl $crate::attempt::Rung for $name {
            const LADDER: &'static str = $question;
            const OWNER: &'static str = env!("CARGO_PKG_NAME");
            $( const EQUAL: bool = $crate::ladder!(@equal $equal); )?
            fn name(self) -> &'static str {
                match self {
                    $( $name::$rung => $label, )+
                }
            }
        }
    };
}
