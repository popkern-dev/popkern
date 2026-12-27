//! The body of [`crate::boolean`] and [`crate::boolean_with_options`]:
//! input checks, the pipeline under a non-manifold policy, and the
//! naming and lineage of the result.

use popkern_core::naming::Minting;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind};

use crate::error::BoolError;
use crate::{BoolOperation, entity_naming_result, operation, options};

/// `result`'s history said of the operands as `given`, where a general one
/// was read as its pieces.
fn of_the_given(
    result: &mut BRep,
    given: [popkern_core::topology::entity_history::BodyIdentity; 2],
    read: [&BRep; 2],
) {
    for (given, read) in given.into_iter().zip(read) {
        if given != read.identity() {
            result.follow_history(&read.step());
        }
    }
}

/// [`crate::boolean`] under `policy`, a non-manifold result as the
/// pipeline answers it: manifold pieces in one body under the split and
/// general policies (`crate::split_serve` serves them). `named` names the
/// pieces by matching ([`crate::matched_names`]).
pub(crate) fn boolean_under(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    tol: Tolerance,
    named: Option<Minting>,
    policy: options::NonManifoldPolicy,
) -> Result<crate::split_serve::Pieces, BoolError> {
    crate::kind_gate::require_size_box(&[&a, &b])?;
    // A boolean of solids (empty operands go on to the pre-check's
    // "no faces" finding). A sheet is refused with its own error, whose
    // remediation names the sheet booleans (§2.3); any other kind (a
    // general body, a wire) with the kind gate's.
    // The general policy reads general operands as their manifold
    // pieces and runs split; the entry point glues the result.
    let held: Vec<_> = if policy == options::NonManifoldPolicy::General {
        crate::general::held_contacts(&a)
            .into_iter()
            .chain(crate::general::held_contacts(&b))
            .collect()
    } else {
        Vec::new()
    };
    let given = [a.identity(), b.identity()];
    let (a, b) = if policy == options::NonManifoldPolicy::General {
        (
            crate::general::operand_pieces(a, 0)?,
            crate::general::operand_pieces(b, 1)?,
        )
    } else {
        (a, b)
    };
    let kinds = [a.body_kind(), b.body_kind()];
    let a_is_sheet = kinds[0] == BodyKind::Sheet;
    let b_is_sheet = kinds[1] == BodyKind::Sheet;
    if a_is_sheet || b_is_sheet {
        return Err(BoolError::OpenShellNotSupported {
            a: a_is_sheet,
            b: b_is_sheet,
        });
    }
    for (operand, kind) in kinds.into_iter().enumerate() {
        if !matches!(kind, BodyKind::Solid | BodyKind::Empty) {
            return Err(BoolError::UnsupportedBodyKind {
                operation: "boolean",
                operand,
                kind,
                accepted: &[BodyKind::Solid],
            });
        }
    }

    // An operand thinner than the tolerance has no inside at its
    // resolution: the result is the other operand or empty (PK-1131),
    // reported as a sub-tolerance feature.
    // Each operand's face boxes, built once for the tests here and the
    // intersection stage (PK-1161).
    let boxes = [
        crate::face_bounding_boxes(&a),
        crate::face_bounding_boxes(&b),
    ];
    for (operand, body) in [&a, &b].into_iter().enumerate() {
        if let Some(thin) = crate::sub_tolerance::thin_operand_in(body, &boxes[operand], &tol) {
            crate::sub_tolerance::record(crate::sub_tolerance::SubToleranceFeature {
                kind: crate::sub_tolerance::SubToleranceKind::OperandVanished { operand },
                location: thin.location,
                measured_width: thin.width,
                tolerance: tol.linear(),
            });
            let mut whole = crate::sub_tolerance::resolve(op, &a, &b, operand);
            of_the_given(&mut whole, given, [&a, &b]);
            return Ok(crate::split_serve::Pieces::whole(whole));
        }
    }

    // No perturbation retry: plan Stage 7d retired it after it fired on
    // no boolean over three whole-suite runs (`boolean_with_perturbation`
    // remains an explicit opt-in).
    let (mut result, touches) = operation::execute_boolean_with_touches(
        op,
        &a,
        &b,
        &tol,
        policy,
        Some([&boxes[0], &boxes[1]]),
        &held,
    )?;
    crate::history_check::check("boolean", &result, &[&a, &b], &tol);
    of_the_given(&mut result, given, [&a, &b]);
    // The general policy's glue at construction's touches, where no
    // naming runs before it (naming scheme 5 names the pieces here, and
    // the glue then detects as it did: `split_serve::serve_one`).
    if policy == options::NonManifoldPolicy::General && named.is_none() {
        result = crate::general::glue_at_touches(result, &touches)?;
    }
    // A result thinner than the tolerance everywhere has no inside
    // either (a lens a tolerance deep): it is empty, and reported. A
    // union holds both operands, each found above to have an inside, so
    // it has one too and is not tested (PK-1161: the test cost every
    // union a tenth of a millisecond on a 50-face prism).
    if op != BoolOperation::Union
        && !result.faces.is_empty()
        && let Some(thin) = crate::sub_tolerance::thin_operand(&result, &tol)
    {
        crate::sub_tolerance::record(crate::sub_tolerance::SubToleranceFeature {
            kind: crate::sub_tolerance::SubToleranceKind::ResultVanished,
            location: thin.location,
            measured_width: thin.width,
            tolerance: tol.linear(),
        });
        return Ok(crate::split_serve::Pieces::whole(BRep::new()));
    }
    if op == BoolOperation::Union
        && let Some(slot) =
            crate::sub_tolerance::closed_slot_in((&a, &boxes[0]), (&b, &boxes[1]), &tol)
    {
        crate::sub_tolerance::record_closed_slots(&[slot], &tol);
    }
    if let Some(minting) = named {
        entity_naming_result::name_result(&mut result, &a, &[&b], minting, &tol);
    }
    Ok(crate::split_serve::Pieces {
        body: result,
        contacts: touches.contacts,
    })
}

/// [`crate::boolean_with_options`] as a list of bodies: one body, except under
/// [`crate::NonManifoldPolicy::SplitToManifold`] a result whose manifold
/// pieces touch, each piece its own valid body (in slot order).
///
/// # Errors
///
/// As [`crate::boolean_with_options`], never [`BoolError::SplitIntoBodies`].
pub fn boolean_bodies(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    options: &crate::BoolOptions,
) -> Result<Vec<BRep>, BoolError> {
    popkern_core::kept_report!({
        let tol = popkern_core::tolerance::Tolerance::default();
        let mut joined = crate::coincidence::fit::Joined::default();
        let b = crate::coincidence::fit::close_gaps(&[&a], b, options.fit, &mut joined)?;
        let pieces = boolean_under(op, a, b, tol, None, options.non_manifold)
            .map(|pieces| pieces.stamped(&joined));
        crate::split_serve::serve_bodies(pieces, options.non_manifold)
    })
}

/// [`crate::boolean_with_options`]: the pipeline's answer served as one
/// body under `options`.
pub(crate) fn boolean_one(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    tol: Tolerance,
    options: &crate::BoolOptions,
) -> Result<BRep, BoolError> {
    let mut joined = crate::coincidence::fit::Joined::default();
    let b = crate::coincidence::fit::close_gaps(&[&a], b, options.fit, &mut joined)?;
    let pieces = boolean_under(op, a, b, tol, None, options.non_manifold)
        .map(|pieces| pieces.stamped(&joined));
    crate::split_serve::serve_one(pieces, options.non_manifold)
}
