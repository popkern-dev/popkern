//! A set expression by two-operand booleans: what stands in for a partition
//! that declined.
//!
//! A step's result may touch itself where the finished one does not: two
//! cubes meeting along an edge, and a third laid over the edge after them.
//! So the steps keep touching pieces beside each other with where they meet,
//! and only the finished body is asked whether it touches itself
//! ([`finished`]). Taken as the answer, a step's contact declined bodies the
//! partition serves (PK-1464).

use popkern_core::attempt::{Budget, Rung};
use popkern_core::topology::BRep;

use super::nary::{FALLBACK_COUNTING_LIMIT, NaryRung, Work};
use super::{BodySet, SetExpr};
use crate::contact_curves::Touches;
use crate::error::{BoolError, BoolOperation};
use crate::options::NonManifoldPolicy;
use crate::split_serve::Pieces;

/// The policy a step runs under for an answer under `policy`: its touching
/// pieces are kept, never declined.
fn step_policy(policy: NonManifoldPolicy) -> NonManifoldPolicy {
    match policy {
        NonManifoldPolicy::Decline | NonManifoldPolicy::SplitToManifold => {
            NonManifoldPolicy::SplitToManifold
        }
        NonManifoldPolicy::General => NonManifoldPolicy::General,
    }
}

/// The last step's result as the answer: where touching pieces are not
/// served, it must touch itself nowhere. Read from its topology, then at the
/// places a step's pieces met, since one of them may be gone by now.
///
/// # Errors
///
/// [`BoolError::NonManifoldResult`] with the contacts left.
pub(super) fn finished(work: &Work<'_>, pieces: Pieces) -> Result<Pieces, BoolError> {
    if work.options.non_manifold != NonManifoldPolicy::Decline || pieces.contacts.is_empty() {
        return Ok(pieces);
    }
    let read = |body: BRep, points| {
        let touches = Touches {
            points,
            ..Touches::default()
        };
        crate::operation::answer_contacts(
            body,
            &touches,
            &work.tolerance,
            NonManifoldPolicy::Decline,
        )
    };
    let met = pieces.contacts.iter().map(|c| c.location).collect();
    let (body, _) = read(pieces.body, Vec::new())?;
    let (body, contacts) = read(body, met)?;
    Ok(Pieces { body, contacts })
}

/// `a op b` with an empty body as the identity it is. The contacts
/// the operands' pieces carried into the step stay where they still
/// lie on the result's boundary, beside the step's own: a fold step's
/// boolean reads only the touches of its two operands, never those
/// between one operand's own pieces (the fold is the partition's
/// fallback rung, W3e).
pub(super) fn combine(
    work: &Work<'_>,
    op: BoolOperation,
    a: Pieces,
    b: Pieces,
    budget: &mut Budget,
) -> Result<Pieces, BoolError> {
    let empty = |x: &Pieces| x.body.faces.is_empty();
    match (op, empty(&a), empty(&b)) {
        (BoolOperation::Union, true, _) => Ok(b),
        (BoolOperation::Union, _, true) => Ok(a),
        (BoolOperation::Intersection, true, _) | (BoolOperation::Subtraction, true, _) => Ok(a),
        (BoolOperation::Intersection, _, true) => Ok(b),
        (BoolOperation::Subtraction, _, true) => Ok(a),
        (
            BoolOperation::Union | BoolOperation::Intersection | BoolOperation::Subtraction,
            false,
            false,
        ) => {
            budget.spend(NaryRung::LADDER)?;
            let steps = [a.body.step(), b.body.step()];
            let carried: Vec<_> = a.contacts.into_iter().chain(b.contacts).collect();
            let mut out = crate::bool_api_core::boolean_under(
                op,
                a.body,
                b.body,
                work.tolerance,
                None,
                step_policy(work.options.non_manifold),
            )?;
            for step in &steps {
                out.body.follow_history(step);
            }
            if !carried.is_empty() && !out.body.faces.is_empty() {
                let boxes = crate::intersect::compute_face_aabbs(&out.body);
                out.contacts.extend(carried.into_iter().filter(|c| {
                    crate::postprocess::zero_thickness::on_body_boundary(
                        &c.location,
                        &out.body,
                        &boxes,
                        &work.tolerance,
                    )
                }));
            }
            Ok(out)
        }
    }
}

/// `expr` by two-operand booleans; `None` when it cannot be expanded.
pub(super) fn fold(
    work: &Work<'_>,
    expr: &SetExpr,
    budget: &mut Budget,
) -> Option<Result<Pieces, BoolError>> {
    let n = work.bodies.len();
    let (op, x, y) = match expr {
        SetExpr::Body(i) => return (*i < n).then(|| Ok(work.operand(*i))),
        SetExpr::Any => return Some(all(work, BoolOperation::Union, budget)),
        SetExpr::All => return Some(all(work, BoolOperation::Intersection, budget)),
        SetExpr::And(x, y) => (BoolOperation::Intersection, x, y),
        SetExpr::Or(x, y) => (BoolOperation::Union, x, y),
        SetExpr::Minus(x, y) => (BoolOperation::Subtraction, x, y),
        counting => {
            return (n <= FALLBACK_COUNTING_LIMIT)
                .then(|| disjunctive(work, |m| counting.holds(m, n), budget));
        }
    };
    let a = fold(work, x, budget)?;
    let b = fold(work, y, budget)?;
    Some(a.and_then(|a| b.and_then(|b| combine(work, op, a, b, budget))))
}

/// Every body combined by `op`, in order.
pub(super) fn all(
    work: &Work<'_>,
    op: BoolOperation,
    budget: &mut Budget,
) -> Result<Pieces, BoolError> {
    let mut acc = Pieces::whole(BRep::new());
    for k in 0..work.bodies.len() {
        acc = match k {
            0 => work.operand(k),
            _ => combine(work, op, acc, work.operand(k), budget)?,
        };
    }
    Ok(acc)
}

/// ∪ over the membership subsets `keep` accepts of (∩ the subset − ∪
/// the rest).
pub(super) fn disjunctive(
    work: &Work<'_>,
    keep: impl Fn(&BodySet) -> bool,
    budget: &mut Budget,
) -> Result<Pieces, BoolError> {
    let n = work.bodies.len();
    let mut acc = Pieces::whole(BRep::new());
    for mask in 1u64..(1u64 << n) {
        let inside: Vec<usize> = (0..n).filter(|&i| mask & (1 << i) != 0).collect();
        if !keep(&BodySet::of(&inside)) {
            continue;
        }
        let mut term = work.operand(inside[0]);
        for &i in &inside[1..] {
            term = combine(
                work,
                BoolOperation::Intersection,
                term,
                work.operand(i),
                budget,
            )?;
        }
        for i in (0..n).filter(|i| mask & (1 << i) == 0) {
            term = combine(
                work,
                BoolOperation::Subtraction,
                term,
                work.operand(i),
                budget,
            )?;
        }
        acc = combine(work, BoolOperation::Union, acc, term, budget)?;
    }
    Ok(acc)
}
