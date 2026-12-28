//! A boolean of N bodies by set expression, with the recorded pairwise
//! fallback (design 7.3, I.3).
//!
//! The partition answers in one pass. When it declines (a stage of its
//! complex cannot be built), the expression is a boolean formula and
//! two-operand booleans evaluate it: the structural nodes fold directly
//! (a body, ∧, ∨, −, all of them, any of them); the counting nodes
//! (exactly one, odd, at least k) by their disjunctive form over the
//! membership subsets, for at most [`FALLBACK_COUNTING_LIMIT`] bodies.
//! A fallback is recorded (`PartitionFallback` shadow line), never
//! silent; one that itself fails returns the partition's decline.

use popkern_core::attempt::{Budget, Climb, Rung};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::{BodySet, SetExpr, partition};
use crate::coincidence::fit::{Joined, close_gaps};
use crate::decision::BoolDecision;
use crate::error::{BoolError, BoolOperation, ContactKind, NonManifoldContact};
use crate::options::BoolOptions;
use crate::split_serve::Pieces;
use std::borrow::Cow;

/// The most bodies a counting expression's fallback expands over (its
/// disjunctive form has up to 2ⁿ terms).
pub const FALLBACK_COUNTING_LIMIT: usize = 6;

/// The two-operand booleans a declined partition's fallback may make
/// before it gives up ([`BoolError::AttemptsExhausted`]): four times the
/// most any body of the test suite or the corpus sample needed.
const PAIRWISE_LIMIT: usize = 8;

popkern_core::ladder! {
    /// How a selection of many bodies is evaluated.
    pub(crate) enum NaryRung: "N-body boolean" {
        /// One partition of space by all the bodies.
        Partition => "partition",
        /// Two bodies at a time.
        Pairwise => "pairwise booleans",
    }
}

/// The body `expr` keeps of `bodies`: the partition's selection, or the
/// pairwise fallback when the partition declines.
///
/// # Errors
///
/// The partition's errors that are answers rather than declines
/// (non-manifold result, unsupported body kind, too many bodies, a bad
/// expression, cancellation) as they come; a decline when the fallback
/// fails too or cannot expand the expression.
pub fn nary_boolean(
    bodies: &[&BRep],
    expr: &SetExpr,
    options: &BoolOptions,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let pieces = nary_pieces(bodies, expr, tolerance, options);
        crate::split_serve::serve_one(pieces, options.non_manifold)
    })
}

/// [`nary_boolean`] as a list of bodies: one body, except under
/// `SplitToManifold` a result whose manifold pieces touch, each piece
/// its own valid body (as [`crate::boolean_bodies`]).
///
/// # Errors
///
/// As [`nary_boolean`], never [`BoolError::SplitIntoBodies`].
pub fn nary_boolean_bodies(
    bodies: &[&BRep],
    expr: &SetExpr,
    options: &BoolOptions,
) -> Result<Vec<BRep>, BoolError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let pieces = nary_pieces(bodies, expr, tolerance, options);
        crate::split_serve::serve_bodies(pieces, options.non_manifold)
    })
}

/// [`nary_boolean`] as the pipeline answers it: a non-manifold result
/// as manifold pieces in one body under the split and general policies.
fn nary_pieces(
    bodies: &[&BRep],
    expr: &SetExpr,
    tolerance: Tolerance,
    options: &BoolOptions,
) -> Result<Pieces, BoolError> {
    let mut joined = Joined::default();
    let fitted = fitted(bodies, options.fit, &mut joined)?;
    let refs: Vec<&BRep> = fitted.iter().map(|b| b.as_ref()).collect();
    let bodies = refs.as_slice();
    let held = held_contacts(bodies, options);
    let given = bodies;
    let pieces = general_operands(bodies, options)?;
    let bodies: Vec<&BRep> = match &pieces {
        Some(pieces) => pieces.iter().collect(),
        None => bodies.to_vec(),
    };
    let work = Work {
        bodies: &bodies,
        held: &held,
        tolerance,
        options,
    };
    let served = evaluate(
        &work,
        Some(expr),
        |p| p.select_pieces(expr, options.non_manifold),
        |budget| fold(&work, expr, budget),
    );
    of_the_given(served, given, &bodies).map(|pieces| pieces.stamped(&joined))
}

/// The bodies, each brought onto the ones before it where a looser fit asks,
/// and the edges that joined.
fn fitted<'a>(
    bodies: &[&'a BRep],
    fit: crate::Fit,
    joined: &mut Joined,
) -> Result<Vec<Cow<'a, BRep>>, BoolError> {
    let mut out: Vec<Cow<'a, BRep>> = Vec::with_capacity(bodies.len());
    for &body in bodies {
        let next = if fit.is_resolution() {
            Cow::Borrowed(body)
        } else {
            let kept: Vec<&BRep> = out.iter().map(|b| b.as_ref()).collect();
            Cow::Owned(close_gaps(&kept, body.clone(), fit, joined)?)
        };
        out.push(next);
    }
    Ok(out)
}

/// Under the general policy, where the bodies touch themselves
/// (`general::held_contacts`): taken apart into pieces, those contacts
/// are met by no pair of them, so the contact reading takes them beside
/// construction's touches (W3e). One list per body.
fn held_contacts(bodies: &[&BRep], options: &BoolOptions) -> Vec<Vec<NonManifoldContact>> {
    bodies
        .iter()
        .map(|b| {
            if options.non_manifold != crate::options::NonManifoldPolicy::General {
                return Vec::new();
            }
            crate::general::held_contacts(b)
                .into_iter()
                .map(|location| NonManifoldContact {
                    kind: ContactKind::Vertex,
                    location,
                })
                .collect()
        })
        .collect()
}

/// `served`, its history said of the operands as given where a general one
/// was read as its pieces.
fn of_the_given(
    served: Result<Pieces, BoolError>,
    given: &[&BRep],
    read: &[&BRep],
) -> Result<Pieces, BoolError> {
    let mut served = served?;
    for (given, read) in given.iter().zip(read) {
        if given.identity() != read.identity() {
            served.body.follow_history(&read.step());
        }
    }
    Ok(served)
}

/// Under the general policy, the bodies as manifold pieces (a general
/// body taken apart); the entry point glues the result. `None`
/// otherwise.
fn general_operands(
    bodies: &[&BRep],
    options: &BoolOptions,
) -> Result<Option<Vec<BRep>>, BoolError> {
    if options.non_manifold != crate::options::NonManifoldPolicy::General {
        return Ok(None);
    }
    let pieces = bodies
        .iter()
        .enumerate()
        .map(|(i, b)| crate::general::operand_pieces((*b).clone(), i))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some(pieces))
}

/// The bodies of one evaluation, the contacts each held
/// (`held_contacts`), and how it is asked for.
struct Work<'a> {
    bodies: &'a [&'a BRep],
    held: &'a [Vec<NonManifoldContact>],
    tolerance: Tolerance,
    options: &'a BoolOptions,
}

impl Work<'_> {
    /// Body `k` as a fold operand, with the contacts it held.
    fn operand(&self, k: usize) -> Pieces {
        Pieces {
            body: self.bodies[k].clone().as_result(),
            contacts: self.held.get(k).cloned().unwrap_or_default(),
        }
    }

    /// The two-operand booleans a fallback over these bodies may make:
    /// [`PAIRWISE_LIMIT`], and never less than one evaluation of them all.
    /// That is a fold, or, for as few as a counting expression expands
    /// over, the expansion: at most one boolean for each body in each of
    /// its `2ⁿ` terms.
    fn budget(&self) -> Budget {
        let n = self.bodies.len();
        let once = if n <= FALLBACK_COUNTING_LIMIT {
            n << n
        } else {
            n
        };
        Budget::new(PAIRWISE_LIMIT.max(once))
    }
}

/// What `select` keeps of the partition of the bodies, or on a decline
/// the same selection by `pairwise` booleans (`None`: it has no such
/// form).
fn evaluate(
    work: &Work<'_>,
    expr: Option<&SetExpr>,
    select: impl Fn(super::Partition) -> Result<Pieces, BoolError>,
    pairwise: impl Fn(&mut Budget) -> Option<Result<Pieces, BoolError>>,
) -> Result<Pieces, BoolError> {
    let mut declined: Option<BoolError> = None;
    let mut climb = Climb::new(&NaryRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            NaryRung::Partition => {
                let selected = partition(work.bodies)
                    .map(|p| p.holding(work.held.iter().flatten().cloned()))
                    .and_then(&select);
                match selected {
                    Err(e) if !is_answer(&e) => {
                        climb.declined(e.clone());
                        declined = Some(e);
                    }
                    settled => return climb.settle(settled),
                }
            }
            NaryRung::Pairwise => {
                let mut budget = work.budget();
                match pairwise(&mut budget) {
                    None => climb.skipped("the selection has no pairwise form"),
                    Some(Ok(body)) => {
                        if let Some(declined) = declined.take() {
                            climb.line(BoolDecision::PartitionFallback {
                                bodies: work.bodies.len(),
                                expr: expr.cloned(),
                                declined,
                            });
                        }
                        climb.served();
                        return Ok(body);
                    }
                    // Its answer (a non-manifold result) over the
                    // partition's decline: two balls exactly a tolerance
                    // apart declined an invalid edge where the fold declined
                    // non-manifold at their contact, as the two-operand
                    // union does (PK-1183).
                    Some(Err(e)) if is_answer(&e) => return climb.settle(Err(e)),
                    Some(Err(e)) => {
                        climb.declined(e.clone());
                        declined.get_or_insert(e);
                    }
                }
            }
        }
    }
    Err(declined.unwrap_or_else(|| climb.exhausted().into()))
}

/// Whether an error settles the evaluation: it is about the bodies, the
/// expression or the result, or the caller stopped it.
fn is_answer(e: &BoolError) -> bool {
    matches!(
        e,
        BoolError::NonManifoldResult { .. }
            | BoolError::UnsupportedBodyKind { .. }
            | BoolError::TooManyBodies { .. }
            | BoolError::DegenerateInput(_)
            | BoolError::AttemptsExhausted(_)
            | BoolError::Cancelled
    )
}

/// [`nary_boolean`] by a predicate on each region's bodies (the
/// code-only form); its fallback is the disjunctive form, for at most
/// [`FALLBACK_COUNTING_LIMIT`] bodies.
///
/// # Errors
///
/// As [`nary_boolean`].
pub fn nary_boolean_where(
    bodies: &[&BRep],
    keep: impl Fn(&BodySet) -> bool,
    options: &BoolOptions,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let pieces = nary_where_pieces(bodies, keep, tolerance, options);
        crate::split_serve::serve_one(pieces, options.non_manifold)
    })
}

/// [`nary_boolean_where`] as a list of bodies (as
/// [`nary_boolean_bodies`]).
///
/// # Errors
///
/// As [`nary_boolean_where`], never [`BoolError::SplitIntoBodies`].
pub fn nary_boolean_where_bodies(
    bodies: &[&BRep],
    keep: impl Fn(&BodySet) -> bool,
    options: &BoolOptions,
) -> Result<Vec<BRep>, BoolError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let pieces = nary_where_pieces(bodies, keep, tolerance, options);
        crate::split_serve::serve_bodies(pieces, options.non_manifold)
    })
}

/// [`nary_boolean_where`] as the pipeline answers it (see
/// [`nary_pieces`]).
fn nary_where_pieces(
    bodies: &[&BRep],
    keep: impl Fn(&BodySet) -> bool,
    tolerance: Tolerance,
    options: &BoolOptions,
) -> Result<Pieces, BoolError> {
    let mut joined = Joined::default();
    let fitted = fitted(bodies, options.fit, &mut joined)?;
    let refs: Vec<&BRep> = fitted.iter().map(|b| b.as_ref()).collect();
    let bodies = refs.as_slice();
    let held = held_contacts(bodies, options);
    let given = bodies;
    let pieces = general_operands(bodies, options)?;
    let bodies: Vec<&BRep> = match &pieces {
        Some(pieces) => pieces.iter().collect(),
        None => bodies.to_vec(),
    };
    let work = Work {
        bodies: &bodies,
        held: &held,
        tolerance,
        options,
    };
    let served = evaluate(
        &work,
        None,
        |p| p.select_where_pieces(&keep, options.non_manifold),
        |budget| {
            (bodies.len() <= FALLBACK_COUNTING_LIMIT).then(|| disjunctive(&work, &keep, budget))
        },
    );
    of_the_given(served, given, &bodies).map(|pieces| pieces.stamped(&joined))
}

/// `a op b` with an empty body as the identity it is. The contacts
/// the operands' pieces carried into the step stay where they still
/// lie on the result's boundary, beside the step's own: a fold step's
/// boolean reads only the touches of its two operands, never those
/// between one operand's own pieces (the fold is the partition's
/// fallback rung, W3e).
fn combine(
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
                work.options.non_manifold,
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
fn fold(work: &Work<'_>, expr: &SetExpr, budget: &mut Budget) -> Option<Result<Pieces, BoolError>> {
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
fn all(work: &Work<'_>, op: BoolOperation, budget: &mut Budget) -> Result<Pieces, BoolError> {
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
fn disjunctive(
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

#[cfg(test)]
#[path = "nary_tests.rs"]
mod tests;
