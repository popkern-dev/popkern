//! Structured record of the cellular stage's declines.
//!
//! The boolean pipeline's selection is the order-independent cellular
//! decomposition (the complex primary, the cellular classifier its
//! fallback). Graph-merge selection once caught its declines; plan
//! Stage 7d retired it, and a decline now goes to the complex rescue
//! or declines the boolean. Every time the cellular stage declines,
//! the pipeline records WHY as a decision record
//! ([`crate::decision::BoolDecision::MergeFallback`], read from a
//! caller's log with `BoolDecision::merge_fallbacks`) and says so once
//! on stderr — a silent route change here previously cost a whole
//! campaign of misdirected pcurve archaeology, because the cellular
//! error was discarded with `.ok()` on all builds.

use popkern_core::error::ValidationError;
use popkern_core::topology::FaceHandle;

use crate::error::{BoolError, BoolOperation};

/// Why the cellular stage did not serve.
#[derive(Debug, Clone)]
pub enum MergeFallbackReason {
    /// The cellular assembly returned an error before producing a body.
    CellularError(BoolError),
    /// The cellular body failed validation.
    CellularInvalid(ValidationError),
    /// A face of the cellular body still had no pcurve after the
    /// recompute.
    PcurveIncomplete {
        /// The face.
        face: FaceHandle,
    },
    /// The served body carries free half-edges after post-processing.
    FreeHalfEdges {
        /// How many.
        open: usize,
    },
}

impl MergeFallbackReason {
    /// The reason as the merge-fallback shadow line spells it (the form
    /// it had when the reasons were carried as text).
    pub fn debug_line(&self) -> String {
        match self {
            Self::CellularError(e) => format!("CellularError({:?})", e.to_string()),
            Self::CellularInvalid(e) => format!("CellularInvalid({:?})", e.to_string()),
            Self::PcurveIncomplete { face } => format!(
                "CellularInvalid({:?})",
                format!("face {face:?} pcurve-incomplete after recompute")
            ),
            Self::FreeHalfEdges { open } => format!(
                "CellularInvalid({:?})",
                format!("served body carries {open} free half-edge(s) after post-processing")
            ),
        }
    }
}

/// One cellular decline.
#[derive(Debug, Clone)]
pub struct MergeFallbackEvent {
    /// The boolean operation being executed when the fallback fired.
    pub operation: BoolOperation,
    /// Why cellular selection did not serve.
    pub reason: MergeFallbackReason,
}

/// Record a decline as a decision and emit one unconditional stderr
/// line. The stderr line is deliberate — a decline here changes what
/// serves the result (the complex rescue, or nothing), and that must
/// never be invisible.
pub(crate) fn record_merge_fallback(operation: BoolOperation, reason: MergeFallbackReason) {
    eprintln!(
        "[boolean] cellular declined ({operation:?}): {}",
        reason.debug_line()
    );
    popkern_core::decision::emit(crate::decision::BoolDecision::MergeFallback(
        MergeFallbackEvent { operation, reason },
    ));
}
