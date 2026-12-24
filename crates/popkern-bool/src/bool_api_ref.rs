//! Booleans of borrowed operands (split from `lib.rs` for the file
//! budget).

use crate::*;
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
pub fn boolean_ref(op: BoolOperation, a: &BRep, b: &BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean(op, a.clone(), b.clone()) })
}

/// Compute the union of two solids (A ∪ B), borrowing both inputs.
///
/// Equivalent to `boolean_ref(BoolOperation::Union, a, b)`.
pub fn union_ref(a: &BRep, b: &BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean_ref(BoolOperation::Union, a, b) })
}

/// Compute the intersection of two solids (A ∩ B), borrowing both inputs.
///
/// Equivalent to `boolean_ref(BoolOperation::Intersection, a, b)`.
pub fn intersection_ref(a: &BRep, b: &BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean_ref(BoolOperation::Intersection, a, b) })
}

/// Subtract `b` from `a` (A − B), borrowing both inputs.
///
/// Equivalent to `boolean_ref(BoolOperation::Subtraction, a, b)`.
pub fn subtraction_ref(a: &BRep, b: &BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({ boolean_ref(BoolOperation::Subtraction, a, b) })
}
