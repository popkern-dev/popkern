//! Settling a chamfer's tolerances (split from `lib_chamfer.rs` for the
//! file budget).

use super::*;
use popkern_core::topology::edit_journal::JournalMark;
use popkern_core::topology::tolerance_policy::{PastCeiling, Touched};

/// Every edge the chamfer changed (the edit journal since `mark`, PK-1394)
/// settled by the tolerance policy, a residual past the ceiling exposed.
pub(crate) fn settle_chamfer_tolerances(brep: &mut BRep, mark: &JournalMark) {
    let touched = Touched {
        past_ceiling: PastCeiling::Expose,
        ..Touched::since(brep, mark)
    };
    brep.settle_tolerances(&touched);
}
