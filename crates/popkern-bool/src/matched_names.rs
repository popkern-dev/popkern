//! Results named by matching their shape against the operands', as naming
//! schemes 1 to 8 named them.
//!
//! Only a document stored under one of those schemes is named this way,
//! so that it replays to the names it was made with; every other result
//! is named from its history (`popkern_core::naming_from_history`).

use popkern_core::naming::Minting;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::bool_api_core::boolean_under;
use crate::entity_naming_result::name_result;
use crate::{BoolError, BoolOperation, BoolOptions, NonManifoldPolicy};

/// Name `result` after the bodies it was made of, by `minting`'s scheme:
/// `target`'s unchanged entities clear of every tool keep their names,
/// the rest are named by the entities they are found to be pieces of. A
/// split's kept pieces are named together, as one body, so their names
/// stay distinct.
///
/// ```
/// use popkern_bool::{BoolOptions, SetExpr, nary_boolean, name_by_matching};
/// use popkern_core::naming::{Minting, OperationId};
/// use popkern_core::{geometry::Transform3, tolerance::Tolerance, topology::BRep};
///
/// let a = BRep::unit_cube().unwrap();
/// let b = BRep::unit_cube()
///     .unwrap()
///     .transform(&Transform3::translation(0.5, 0.5, 0.5))
///     .unwrap();
/// let mut body = nary_boolean(&[&a, &b], &SetExpr::Any, &BoolOptions::default()).unwrap();
/// let stored = Minting::new(OperationId(7)).by_scheme(8);
/// name_by_matching(&mut body, &a, &[&b], &Tolerance::default(), stored);
/// assert!(body.faces.values().all(|f| f.name.is_some()));
/// ```
pub fn name_by_matching(
    result: &mut BRep,
    target: &BRep,
    tools: &[&BRep],
    tolerance: &Tolerance,
    minting: Minting,
) {
    name_result(result, target, tools, minting, tolerance);
}

/// [`crate::boolean_bodies`], its bodies named by matching.
///
/// # Errors
///
/// As [`crate::boolean_bodies`].
pub fn boolean_bodies_by_matching(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    options: &BoolOptions,
    minting: Minting,
) -> Result<Vec<BRep>, BoolError> {
    popkern_core::kept_report!({
        let tol = Tolerance::default();
        let policy = options.non_manifold;
        let mut joined = crate::coincidence::fit::Joined::default();
        let b = crate::coincidence::fit::close_gaps(&[&a], b, options.fit, &mut joined)?;
        if policy == NonManifoldPolicy::General && minting.scheme >= 6 {
            // Scheme 6 (PK-1160) names a general result once its pieces
            // are glued, so what the glue makes (a contact point, the
            // pieces of an edge split there) is named with the rest;
            // scheme 5 named the pieces and left those unnamed.
            let (target, tool) = (a.clone(), b.clone());
            let pieces =
                boolean_under(op, a, b, tol, None, policy).map(|pieces| pieces.stamped(&joined));
            let mut body = crate::split_serve::serve_one(pieces, policy)?;
            name_result(&mut body, &target, &[&tool], minting, &tol);
            return Ok(vec![body]);
        }
        let pieces = boolean_under(op, a, b, tol, Some(minting), policy)
            .map(|pieces| pieces.stamped(&joined));
        crate::split_serve::serve_bodies(pieces, policy)
    })
}

/// [`crate::boolean`], its result named by matching.
///
/// # Errors
///
/// As [`crate::boolean`].
pub fn boolean_by_matching(
    op: BoolOperation,
    a: BRep,
    b: BRep,
    minting: Minting,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let decline = NonManifoldPolicy::Decline;
        boolean_under(op, a, b, Tolerance::default(), Some(minting), decline)
            .map(|pieces| pieces.body)
    })
}
