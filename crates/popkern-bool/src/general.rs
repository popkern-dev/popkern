//! `NonManifoldPolicy::General`: a boolean's non-manifold result served
//! as one general body (PK-1106, PK-1115).
//!
//! The split pipeline serves the result as manifold pieces that touch
//! without sharing (an intermediate); gluing them where they touch,
//! from their geometry alone (`BRep::glue_touching`), makes the general
//! body those pieces are. A general operand enters the same way in
//! reverse: taken apart into its manifold pieces
//! (`BRep::separate_at_contacts`), which the glue closes again.

use popkern_core::topology::{BRep, BodyKind};

use popkern_core::attempt::Climb;

use crate::decision::BoolDecision;
use crate::error::BoolError;

popkern_core::ladder! {
    /// How touching pieces are glued into one general body.
    pub(crate) enum GlueRung: "general glue" {
        /// At the touches the boolean's construction found.
        AtTouches => "glue at the found touches",
        /// Where a search of the pieces finds them touching: a found
        /// contact the glue cannot take (a curve core cannot imprint yet).
        Detecting => "glue where a search finds touches",
    }
}

/// `body` as an operand the split pipeline reads: a general body taken
/// apart into its manifold pieces, any other kind as it is.
pub(crate) fn operand_pieces(mut body: BRep, operand: usize) -> Result<BRep, BoolError> {
    if body.body_kind() != BodyKind::General {
        return Ok(body);
    }
    body.begin_history();
    body.separate_at_contacts()
        .map_err(|_| BoolError::UnsupportedBodyKind {
            operation: "boolean",
            operand,
            kind: BodyKind::General,
            accepted: &[BodyKind::Solid, BodyKind::General],
        })?;
    Ok(body)
}

/// Where `body` touches itself, as points: each topology contact's
/// location (`BRep::contacts`: a vertex several fans share, a contact
/// edge's midpoint). A general operand enters a boolean as its pieces
/// (`operand_pieces`), and no face pair of the two operands meets its
/// own contacts: these go to the contact reading beside construction's
/// touches (W3e), and the glue makes them again.
pub(crate) fn held_contacts(body: &BRep) -> Vec<popkern_core::geometry::Point3> {
    if body.body_kind() != BodyKind::General {
        return Vec::new();
    }
    body.contacts().into_iter().map(|c| c.location).collect()
}

/// The pieces `pieces` glued where they touch into one general body,
/// served when it validates; pieces that touch nowhere as they are.
///
/// # Errors
///
/// [`BoolError::GeneralBodyDeclined`] with the glue's decline or the
/// glued body's first validation issue (a `GeneralDeclined` shadow
/// line too).
pub(crate) fn glue_result(
    pieces: BRep,
    contacts: &[crate::error::NonManifoldContact],
) -> Result<BRep, BoolError> {
    // Pieces construction found touching nowhere are as they are (W3e:
    // the contacts are the contact reading's, not a search's).
    let general = pieces.body_kind() == BodyKind::General;
    if contacts.is_empty() && !general {
        return Ok(pieces);
    }
    let mut body = pieces;
    // Glued already, or left one body by the pipeline: held to the same
    // check either way (corpus ST-V 8872, a shell inside out served).
    let glued = if general {
        Ok(())
    } else {
        body.glue_touching().map(|_| ())
    };
    let cause = match glued {
        Ok(()) => match body.validate_all().into_iter().next() {
            None => return Ok(body),
            Some(issue) => crate::decision::GeneralDeclineCause::GluedInvalid(issue),
        },
        Err(e) => crate::decision::GeneralDeclineCause::GlueFailed(e),
    };
    let reason = cause.to_string();
    popkern_core::decision::emit(BoolDecision::GeneralDeclined { cause });
    Err(BoolError::GeneralBodyDeclined { reason })
}

/// The pieces glued at construction's touches (tangency design §4.8):
/// the general policy's glue where the boolean's construction found
/// where its operands touch, those contacts exact, the detection adding
/// only what they do not cover (a tangent line an analytic arm is silent
/// on, until construction traces tangent curves); the pieces as they are
/// when it found none, or the contact reading found the result touches
/// nowhere (a touch whose other side the operation took away: a rod
/// lying on a block, subtracted, leaves the block's top whole).
///
/// # Errors
///
/// As [`glue_result`].
pub(crate) fn glue_at_touches(
    pieces: BRep,
    touches: &crate::contact_curves::Touches,
) -> Result<BRep, BoolError> {
    if touches.contacts.is_empty() || (touches.points.is_empty() && touches.curves.is_empty()) {
        return Ok(pieces);
    }
    let mut climb = Climb::new(&GlueRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            GlueRung::AtTouches => {
                let mut body = pieces.clone();
                match body.glue_touching_with(&touches.points, &touches.curves) {
                    Ok(_) if body.validate_all().is_empty() => {
                        climb.served();
                        return Ok(body);
                    }
                    outcome => climb.fell_back(BoolDecision::GlueAtTouchesFallback {
                        glue: outcome.err(),
                    }),
                }
            }
            GlueRung::Detecting => {
                return climb.settle(glue_result(pieces, &touches.contacts));
            }
        }
    }
    Err(climb.exhausted().into())
}

#[cfg(test)]
#[path = "general_tests.rs"]
mod tests;
