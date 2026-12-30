//! What a public boolean entry point serves under each non-manifold
//! policy (PK-1115).
//!
//! The pipeline answers a non-manifold result as manifold pieces in one
//! body, touching without sharing: an intermediate. Declined by
//! default; under `General` glued into one general body; under
//! `SplitToManifold` separate bodies, which a single-body entry point
//! cannot return ([`BoolError::SplitIntoBodies`]) and its `_bodies`
//! form does. A result whose pieces touch nowhere is one body under
//! every policy, as the default serves it. Whether they touch is the
//! contact reading's answer, carried beside the body ([`Pieces`]), never
//! a search of it (W3e).

use popkern_core::topology::BRep;

use crate::error::{BoolError, InputFault, NonManifoldContact};
use crate::options::NonManifoldPolicy;

/// The pipeline's answer: the body (under the serving policies its
/// manifold pieces, in one body) and where they touch, as the contact
/// reading found it from construction's topology (W3e): piece serving
/// decides by these, never by a search.
#[derive(Debug, Clone)]
pub(crate) struct Pieces {
    /// The body.
    pub body: BRep,
    /// Where its pieces touch; empty where they touch nowhere.
    pub contacts: Vec<NonManifoldContact>,
}

impl Pieces {
    /// With the edges a looser fit joined carrying the gap closed there.
    pub(crate) fn stamped(mut self, joined: &crate::coincidence::fit::Joined) -> Self {
        joined.stamp(&mut self.body);
        self
    }

    /// A body that touches itself nowhere.
    pub(crate) fn whole(body: BRep) -> Self {
        Self {
            body,
            contacts: Vec::new(),
        }
    }
}

/// One body from the pipeline's answer `pieces` under `policy`.
///
/// # Errors
///
/// The pipeline's error; [`BoolError::GeneralBodyDeclined`];
/// [`BoolError::SplitIntoBodies`] when split pieces touch.
pub(crate) fn serve_one(
    pieces: Result<Pieces, BoolError>,
    policy: NonManifoldPolicy,
) -> Result<BRep, BoolError> {
    let Pieces { body, contacts } = pieces?;
    match policy {
        NonManifoldPolicy::Decline => Ok(body),
        NonManifoldPolicy::General => crate::general::glue_result(body, &contacts),
        NonManifoldPolicy::SplitToManifold => {
            if contacts.is_empty() {
                Ok(body)
            } else {
                Err(BoolError::SplitIntoBodies {
                    bodies: body.solid_regions().len(),
                    contacts,
                })
            }
        }
    }
}

/// The bodies from the pipeline's answer `pieces` under `policy`: one
/// body, except split pieces that touch, each its own body.
///
/// # Errors
///
/// As [`serve_one`], never [`BoolError::SplitIntoBodies`].
pub(crate) fn serve_bodies(
    pieces: Result<Pieces, BoolError>,
    policy: NonManifoldPolicy,
) -> Result<Vec<BRep>, BoolError> {
    match policy {
        NonManifoldPolicy::SplitToManifold => {
            let Pieces { body, contacts } = pieces?;
            if contacts.is_empty() {
                return Ok(vec![body]);
            }
            body.piece_bodies()
                .map_err(|e| BoolError::DegenerateInput(InputFault::PiecesShare(e)))
        }
        _ => serve_one(pieces, policy).map(|b| vec![b]),
    }
}

#[cfg(test)]
#[path = "split_serve_tests.rs"]
mod tests;
