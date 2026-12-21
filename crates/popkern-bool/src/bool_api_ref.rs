//! Booleans of borrowed operands (split from `lib.rs` for the file
//! budget).

use crate::*;
use popkern_core::history::TrackingContext;
use popkern_core::topology::BRep;

/// Perform a boolean operation on two solids, borrowing both inputs.
///
/// Clones `a` and `b` internally before operating. Prefer [`boolean`] when
/// ownership can be transferred to avoid the clone cost.
///
/// # Arguments
///
/// * `op` — the boolean set operation to perform.
/// * `a` — the first (left-hand) operand solid.
/// * `b` — the second (right-hand) operand solid.
/// * `tol` — geometric tolerance for all distance and coincidence tests.
/// * `tracking` — optional tracking context for stable naming.
pub fn boolean_ref(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean(op, a.clone(), b.clone(), tracking) })
}

/// Compute the union of two solids (A ∪ B), borrowing both inputs.
///
/// Equivalent to `boolean_ref(BoolOperation::Union, a, b, tracking)`.
pub fn union_ref(
    a: &BRep,
    b: &BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean_ref(BoolOperation::Union, a, b, tracking) })
}

/// Compute the intersection of two solids (A ∩ B), borrowing both inputs.
///
/// Equivalent to `boolean_ref(BoolOperation::Intersection, a, b, tracking)`.
pub fn intersection_ref(
    a: &BRep,
    b: &BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean_ref(BoolOperation::Intersection, a, b, tracking) })
}

/// Subtract `b` from `a` (A − B), borrowing both inputs.
///
/// Equivalent to `boolean_ref(BoolOperation::Subtraction, a, b, tracking)`.
pub fn subtraction_ref(
    a: &BRep,
    b: &BRep,
    tracking: Option<&mut TrackingContext>,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean_ref(BoolOperation::Subtraction, a, b, tracking) })
}
