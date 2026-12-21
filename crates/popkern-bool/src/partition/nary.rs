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

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::{BodySet, SetExpr, partition};
use crate::error::{BoolError, BoolOperation, ContactKind, NonManifoldContact};
use crate::options::BoolOptions;
use crate::split_serve::Pieces;

/// The most bodies a counting expression's fallback expands over (its
/// disjunctive form has up to 2ⁿ terms).
pub const FALLBACK_COUNTING_LIMIT: usize = 6;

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
    let held = held_contacts(bodies, options);
    let pieces = general_operands(bodies, options)?;
    let bodies: Vec<&BRep> = match &pieces {
        Some(pieces) => pieces.iter().collect(),
        None => bodies.to_vec(),
    };
    let served = partition(&bodies, tolerance)
        .map(|p| p.holding(held.iter().flatten().cloned()))
        .and_then(|p| p.select_pieces(expr, options));
    or_fold(served, &bodies, &held, expr, tolerance, options)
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

/// The partition's answer, or on a decline the fold of `expr` by
/// two-operand booleans (the seam [`nary_boolean`] answers through).
pub(super) fn or_fold(
    served: Result<Pieces, BoolError>,
    bodies: &[&BRep],
    held: &[Vec<NonManifoldContact>],
    expr: &SetExpr,
    tolerance: Tolerance,
    options: &BoolOptions,
) -> Result<Pieces, BoolError> {
    let decline = match decline_of(served) {
        Ok(body) => return Ok(body),
        Err(Ok(answer)) => return Err(answer),
        Err(Err(decline)) => decline,
    };
    match fold(bodies, held, expr, tolerance, options).map(decline_of) {
        Some(Ok(body)) => {
            popkern_core::decision::emit(crate::decision::BoolDecision::PartitionFallback {
                bodies: bodies.len(),
                expr: Some(expr.clone()),
                declined: decline,
            });
            Ok(body)
        }
        // The fold's answer (a non-manifold result) over the partition's
        // decline: two balls exactly a tolerance apart declined an
        // invalid edge where the fold declined non-manifold at their
        // contact, as the two-operand union does (PK-1183).
        Some(Err(Ok(answer))) => Err(answer),
        _ => Err(decline),
    }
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
    let held = held_contacts(bodies, options);
    let pieces = general_operands(bodies, options)?;
    let bodies: Vec<&BRep> = match &pieces {
        Some(pieces) => pieces.iter().collect(),
        None => bodies.to_vec(),
    };
    nary_boolean_where_under(&bodies, keep, tolerance, options, &held)
}

fn nary_boolean_where_under(
    bodies: &[&BRep],
    keep: impl Fn(&BodySet) -> bool,
    tolerance: Tolerance,
    options: &BoolOptions,
    held: &[Vec<NonManifoldContact>],
) -> Result<Pieces, BoolError> {
    let decline = match decline_of(
        partition(bodies, tolerance)
            .map(|p| p.holding(held.iter().flatten().cloned()))
            .and_then(|p| p.select_where_pieces(&keep, options)),
    ) {
        Ok(body) => return Ok(body),
        Err(Ok(answer)) => return Err(answer),
        Err(Err(decline)) => decline,
    };
    if bodies.len() > FALLBACK_COUNTING_LIMIT {
        return Err(decline);
    }
    match disjunctive((bodies, held), &keep, tolerance, options) {
        Ok(body) => {
            popkern_core::decision::emit(crate::decision::BoolDecision::PartitionFallback {
                bodies: bodies.len(),
                expr: None,
                declined: decline,
            });
            Ok(body)
        }
        Err(_) => Err(decline),
    }
}

/// The partition's body; else its error, split into an answer (a
/// non-manifold result, an unsupported body kind, too many bodies, a
/// bad expression, cancellation: `Ok`) or a decline the fallback may
/// rescue (`Err`).
fn decline_of<T>(served: Result<T, BoolError>) -> Result<T, Result<BoolError, BoolError>> {
    served.map_err(|e| match e {
        BoolError::NonManifoldResult { .. }
        | BoolError::UnsupportedBodyKind { .. }
        | BoolError::TooManyBodies { .. }
        | BoolError::DegenerateInput(_)
        | BoolError::Cancelled => Ok(e),
        e => Err(e),
    })
}

/// `a op b` with an empty body as the identity it is. The contacts
/// the operands' pieces carried into the step stay where they still
/// lie on the result's boundary, beside the step's own: a fold step's
/// boolean reads only the touches of its two operands, never those
/// between one operand's own pieces (the fold is the partition's
/// fallback rung, W3e).
fn combine(
    op: BoolOperation,
    a: Pieces,
    b: Pieces,
    tolerance: Tolerance,
    options: &BoolOptions,
) -> Result<Pieces, BoolError> {
    let empty = |x: &Pieces| x.body.faces.is_empty();
    match (op, empty(&a), empty(&b)) {
        (BoolOperation::Union, true, _) => Ok(b),
        (BoolOperation::Union, _, true) => Ok(a),
        (BoolOperation::Intersection, true, _) | (BoolOperation::Subtraction, true, _) => Ok(a),
        (BoolOperation::Intersection, _, true) => Ok(b),
        (BoolOperation::Subtraction, _, true) => Ok(a),
        _ => {
            let carried: Vec<_> = a.contacts.into_iter().chain(b.contacts).collect();
            let mut out = crate::bool_api_core::boolean_under(
                op,
                a.body,
                b.body,
                tolerance,
                None,
                options.non_manifold,
            )?;
            if !carried.is_empty() && !out.body.faces.is_empty() {
                let boxes = crate::intersect::compute_face_aabbs(&out.body);
                out.contacts.extend(carried.into_iter().filter(|c| {
                    crate::postprocess::zero_thickness::on_body_boundary(
                        &c.location,
                        &out.body,
                        &boxes,
                        &tolerance,
                    )
                }));
            }
            Ok(out)
        }
    }
}

/// Body `k` as a fold operand, with the contacts it held
/// (`held_contacts`).
fn operand(bodies: &[&BRep], held: &[Vec<NonManifoldContact>], k: usize) -> Pieces {
    Pieces {
        body: bodies[k].clone(),
        contacts: held.get(k).cloned().unwrap_or_default(),
    }
}

/// `expr` by two-operand booleans; `None` when it cannot be expanded.
fn fold(
    bodies: &[&BRep],
    held: &[Vec<NonManifoldContact>],
    expr: &SetExpr,
    tolerance: Tolerance,
    options: &BoolOptions,
) -> Option<Result<Pieces, BoolError>> {
    let n = bodies.len();
    let all = |op| {
        let mut acc = Pieces::whole(BRep::new());
        for k in 0..n {
            acc = if k == 0 {
                operand(bodies, held, k)
            } else {
                combine(op, acc, operand(bodies, held, k), tolerance, options)?
            };
        }
        Ok(acc)
    };
    let pair = |op, x: &SetExpr, y: &SetExpr| -> Option<Result<Pieces, BoolError>> {
        let a = fold(bodies, held, x, tolerance, options)?;
        let b = fold(bodies, held, y, tolerance, options)?;
        Some(a.and_then(|a| b.and_then(|b| combine(op, a, b, tolerance, options))))
    };
    match expr {
        SetExpr::Body(i) => (*i < n).then(|| Ok(operand(bodies, held, *i))),
        SetExpr::Any => Some(all(BoolOperation::Union)),
        SetExpr::All => Some(all(BoolOperation::Intersection)),
        SetExpr::And(x, y) => pair(BoolOperation::Intersection, x, y),
        SetExpr::Or(x, y) => pair(BoolOperation::Union, x, y),
        SetExpr::Minus(x, y) => pair(BoolOperation::Subtraction, x, y),
        counting => {
            if n > FALLBACK_COUNTING_LIMIT {
                return None;
            }
            Some(disjunctive(
                (bodies, held),
                |m| counting.holds(m, n),
                tolerance,
                options,
            ))
        }
    }
}

/// ∪ over the membership subsets `keep` accepts of (∩ the subset − ∪
/// the rest).
fn disjunctive(
    (bodies, held): (&[&BRep], &[Vec<NonManifoldContact>]),
    keep: impl Fn(&BodySet) -> bool,
    tolerance: Tolerance,
    options: &BoolOptions,
) -> Result<Pieces, BoolError> {
    let n = bodies.len();
    let mut acc = Pieces::whole(BRep::new());
    for mask in 1u64..(1u64 << n) {
        let inside: Vec<usize> = (0..n).filter(|&i| mask & (1 << i) != 0).collect();
        if !keep(&BodySet::of(&inside)) {
            continue;
        }
        let mut term = operand(bodies, held, inside[0]);
        for &i in &inside[1..] {
            term = combine(
                BoolOperation::Intersection,
                term,
                operand(bodies, held, i),
                tolerance,
                options,
            )?;
        }
        for i in (0..n).filter(|i| mask & (1 << i) == 0) {
            term = combine(
                BoolOperation::Subtraction,
                term,
                operand(bodies, held, i),
                tolerance,
                options,
            )?;
        }
        acc = combine(BoolOperation::Union, acc, term, tolerance, options)?;
    }
    Ok(acc)
}
