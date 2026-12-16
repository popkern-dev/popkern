//! Shadow comparison of the cell complex against the cellular
//! classifier (PK-976, plan Stage 7a).
//!
//! With `POPKERN_COMPLEX_SHADOW=1` every cellular boolean also
//! classifies its fragments through the cell complex and records how
//! the two verdicts compare. Nothing served changes. Each comparison
//! and each complex rescue is a decision record
//! ([`crate::decision::BoolDecision`]); the suite-wide measurement (walk
//! completeness, agreement, ray counts) reads them from a log.

use crate::error::{BoolError, BoolOperation};
use popkern_core::error::ValidationError;
use popkern_core::topology::FaceHandle;

/// Why classification through the complex declined, held typed. The
/// decline's types are the complex's own; outside popkern-bool it reads
/// through `Debug`.
#[derive(Clone, PartialEq)]
pub struct ComplexDeclineEvidence(pub(crate) crate::complex::pipeline::ComplexDecline);

impl std::fmt::Debug for ComplexDeclineEvidence {
    /// The decline's debug form, quoted: the shadow line's spelling from
    /// when it was carried as text.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", format!("{:?}", self.0))
    }
}

/// How the complex verdict compared with the cellular one.
#[derive(Debug, Clone, PartialEq)]
pub enum ComplexShadowOutcome {
    /// Identical keep/flip for every fragment.
    Agree,
    /// The verdicts differ on these fragments.
    Disagree {
        /// Fragment indices whose keep or flip differ, each with how.
        fragments: Vec<(usize, ShadowDifference)>,
    },
    /// The complex declined.
    Declined(ComplexDeclineEvidence),
}

/// How the complex's verdict on one fragment differs from the cellular
/// classifier's. Only [`ShadowDifference::Membership`] says the two
/// would serve different point sets; the others are the complex
/// deciding by construction what the cellular path leaves to the
/// assembler and post-processing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShadowDifference {
    /// Both keep the fragment and differ on its flip. The complex
    /// orients every kept face by its component's folded-normal
    /// convention; the cellular assembler re-wires a ring it was handed
    /// the wrong way reversed (measured: every such difference in the
    /// workspace suite was a cellular ring re-wired, the complex's
    /// none).
    Orientation,
    /// A coincident patch both keep, by a different copy: the complex
    /// keeps the copy whose loops bound the whole patch, the cellular
    /// classifier the workpiece's, which its own seam may split.
    CoincidentCopy,
    /// The fragment fills a hole of its own face. The complex never
    /// lifts it; the cellular classifier kept it, and post-processing
    /// removes it with its self-twinned rim.
    HoleFiller,
    /// The verdicts disagree on whether the fragment bounds the result.
    Membership,
}

/// One shadow comparison.
#[derive(Debug, Clone)]
pub struct ComplexShadowEvent {
    /// The operation.
    pub operation: BoolOperation,
    /// Agreement.
    pub outcome: ComplexShadowOutcome,
    /// Fragment count.
    pub fragments: usize,
    /// Point classifications the complex needed (the cellular path
    /// casts at least one per sampled fragment).
    pub classifications: usize,
    /// Non-manifold edges and vertices the complex found in the
    /// result of its own selection.
    pub nonmanifold: (usize, usize),
}

/// What the complex did where the cellular classifier could not serve.
#[derive(Debug, Clone)]
pub enum ComplexRescueOutcome {
    /// It served the boolean.
    Served,
    /// Its selected boundary is non-manifold: the boolean declines
    /// unless graph-merge produces a body `validate_all` accepts.
    NonManifold,
    /// It declined; graph-merge follows.
    Declined(BoolError),
    /// Its body failed validation; graph-merge follows.
    Invalid(ValidationError),
    /// A face of its body still had no pcurve after the recompute;
    /// graph-merge follows.
    PcurveIncomplete {
        /// The face.
        face: FaceHandle,
    },
    /// Its split of a non-manifold boundary served, but the pieces
    /// failed `validate_all` with their contacts recorded; graph-merge's
    /// coincident copies follow.
    SplitRejected(BoolError),
}

/// One complex rescue attempt.
#[derive(Debug, Clone)]
pub struct ComplexRescueEvent {
    /// The operation.
    pub operation: BoolOperation,
    /// What happened.
    pub outcome: ComplexRescueOutcome,
}

/// Record a rescue attempt as a decision (and say it once on stderr: a
/// rescue changes which classifier served the result).
pub(crate) fn record_complex_rescue(operation: BoolOperation, outcome: ComplexRescueOutcome) {
    eprintln!("[boolean] complex rescue ({operation:?}): {outcome:?}");
    popkern_core::decision::emit(crate::decision::BoolDecision::ComplexRescue(
        ComplexRescueEvent { operation, outcome },
    ));
}

/// Record that the complex, serving as the primary classifier, declined
/// and the cellular classifier decided instead (plan Stage 7c; its
/// counter must read 0 before the cellular classifier retires).
pub(crate) fn record_complex_primary_fallback(
    operation: BoolOperation,
    diag: &crate::error::BoolDiagnostics,
) {
    if popkern_core::trace::trace_enabled("complex") {
        let reason = diag
            .error
            .as_ref()
            .map_or_else(|| "no error".to_string(), |e| e.to_string());
        eprintln!("[complex] primary declined ({operation:?}), cellular decides: {reason}");
    }
    popkern_core::decision::emit(crate::decision::BoolDecision::PrimaryFallback {
        operation,
        declined: diag.error.clone(),
    });
}

/// Whether shadow lines are written for this process
/// (`POPKERN_COMPLEX_SHADOW_LOG` set): the validators that only report
/// run then (the corpus oracle's census, W3e).
pub(crate) fn log_enabled() -> bool {
    std::env::var_os("POPKERN_COMPLEX_SHADOW_LOG").is_some()
}

/// Whether shadow comparison is on for this process.
pub(crate) fn shadow_enabled() -> bool {
    std::env::var_os("POPKERN_COMPLEX_SHADOW").is_some_and(|v| v == "1")
}

/// Record that a pass the vertex table's resolution subsumes changed
/// something (`count` edits, the largest `moved` distance): plan §4.3a
/// retires each only when its counter reads 0 over the suite.
pub(crate) fn subsumed_pass_fired(pass: &'static str, count: usize, moved: f64) {
    if count > 0 {
        popkern_core::decision::emit(crate::decision::BoolDecision::SubsumedPass {
            pass,
            count,
            moved,
        });
    }
}

/// Record one comparison as a decision (with a shadow file named, it is
/// also appended to it as one line, so a whole test-suite run, one
/// process per test, can be measured at once).
pub(crate) fn record_complex_shadow(event: ComplexShadowEvent) {
    if popkern_core::trace::trace_enabled("complex") {
        eprintln!("[complex] shadow {event:?}");
    }
    popkern_core::decision::emit(crate::decision::BoolDecision::ComplexShadow(event));
}
