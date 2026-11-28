//! A shell of a served result thinner than the linear tolerance
//! everywhere has no inside (PK-1131, applied per shell).
//!
//! The whole-result rule (`bool_api_core`: a result thinner than the
//! tolerance everywhere is empty) misses a result that is a real body
//! plus a sliver: two records of a tangent crossing running within the
//! tolerance of each other between two nodes close a lens on each of
//! their faces, and where the operation keeps both lenses they bound a
//! shell of their own, a tolerance deep, touching the body only at the
//! nodes (measured: 963, a cylinder crossing a cone at their tangency;
//! B − A kept a 3.8e-5-long lens on both faces, a shell of signed
//! volume −4.7e-17; the general policy served it, failing validity, and
//! the split policy declined because that piece alone is invalid). At
//! the tolerance's resolution the lens's two faces are one place, so
//! the shell holds nothing: its faces are dropped
//! (`BRep::without_faces_touching_at_vertices`) and recorded as a
//! [`SubToleranceKind::PieceVanished`], and the rest of the result
//! answers its contacts as it would have.
//!
//! The test is the operand test (`sub_tolerance::thin_faces_in`) on the
//! faces backed by each shell, run only when the body has more than one
//! shell holding faces; a body every one of whose shells is thin is
//! left to the whole-result rule, and a shell sharing an edge with the
//! rest is kept.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, ShellHandle};
use std::collections::BTreeMap;

use crate::sub_tolerance::{SubToleranceFeature, SubToleranceKind};

/// `body` less its shells thinner than the tolerance everywhere, each
/// recorded; `body` itself when it has one shell holding faces, when
/// no shell is thin, or when every one is.
pub(crate) fn drop_thin_shells(body: BRep, tolerance: &Tolerance) -> BRep {
    let mut by_shell: BTreeMap<ShellHandle, Vec<FaceHandle>> = BTreeMap::new();
    for (f, face) in body.faces.iter() {
        by_shell.entry(face.back).or_default().push(f);
    }
    if by_shell.len() < 2 {
        return body;
    }
    let mut drop = Vec::new();
    let mut thin = Vec::new();
    for faces in by_shell.values() {
        if let Some(found) =
            crate::sub_tolerance::thin_faces_in(&body, faces.clone(), &[], tolerance)
        {
            drop.extend_from_slice(faces);
            thin.push(found);
        }
    }
    if thin.is_empty() || thin.len() == by_shell.len() {
        return body;
    }
    let Ok(served) = body.without_faces_touching_at_vertices(&drop) else {
        return body;
    };
    for found in thin {
        crate::sub_tolerance::record(SubToleranceFeature {
            kind: SubToleranceKind::PieceVanished,
            location: found.location,
            measured_width: found.width,
            tolerance: tolerance.linear(),
        });
    }
    served
}

#[cfg(test)]
#[path = "thin_pieces_tests.rs"]
mod tests;
