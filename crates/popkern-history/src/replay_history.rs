//! What each kind of feature says of where its result came from
//! (PK-1426): every face, edge and vertex of a body a feature serves is a
//! piece of the bodies the feature was given, made from entities of them,
//! or new.
//!
//! A feature's executor works on the body it is given in one step or
//! several. [`Given::take`] opens a history on that body before it runs,
//! and [`Given::answer`] tells each served body's of the bodies as they
//! were given. An entity left unsaid is a `HistoryUnstated` record on the
//! feature's report.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::topology::entity_history::HistoryStep;

use crate::feature::Feature;
use crate::replay_side_effects::ExecuteSideEffects;
use crate::working_bodies::WorkingBodies;

/// What a kind of feature makes its result of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MadeOf {
    /// Of a recipe: nothing of the result is of a body it was given.
    Recipe,
    /// Of the body it works on, and any others it names, each piece where
    /// it stood.
    Bodies,
    /// The same, with faces moved from where they stood.
    MovedBodies,
    /// It serves no body of its own: a reference changes none, a pattern
    /// runs its seeds and merges, each answering for itself.
    Nothing,
}

/// What `feature` makes its result of. A new kind of feature has to say.
pub(crate) fn made_of(feature: &Feature) -> MadeOf {
    match feature {
        Feature::Sketch { .. }
        | Feature::RawBody { .. }
        | Feature::Sweep { .. }
        | Feature::Loft { .. }
        | Feature::Pipe { .. }
        | Feature::HelicalSweep { .. }
        | Feature::Primitive(_)
        | Feature::Fastener { .. }
        | Feature::Hinge { .. }
        | Feature::LivingHinge { .. }
        | Feature::Revolve { .. } => MadeOf::Recipe,
        Feature::Generative { .. }
        | Feature::Extrude { .. }
        | Feature::Fillet { .. }
        | Feature::Chamfer { .. }
        | Feature::Boolean { .. }
        | Feature::Split { .. }
        | Feature::NaryBoolean { .. }
        | Feature::Imprint { .. }
        | Feature::KeepPieces { .. }
        | Feature::SeparatePieces { .. }
        | Feature::DeleteFaces { .. }
        | Feature::RemoveFaces { .. }
        | Feature::TappedHole { .. }
        | Feature::DriveRecess(_)
        | Feature::ClearanceHole { .. }
        | Feature::SeamHinge { .. } => MadeOf::Bodies,
        Feature::Transform { .. }
        | Feature::Shell { .. }
        | Feature::Thicken { .. }
        | Feature::OffsetFaces { .. }
        | Feature::OffsetSolid { .. }
        | Feature::Draft { .. } => MadeOf::MovedBodies,
        Feature::Reference { .. }
        | Feature::LinearPattern { .. }
        | Feature::CircularPattern { .. }
        | Feature::CurvePattern { .. }
        | Feature::Mirror { .. } => MadeOf::Nothing,
    }
}

/// The body a feature works on, as it was given.
pub(crate) struct Given {
    body: BRep,
    opened: HistoryStep,
}

impl Given {
    /// Open a history on `body`, about to be worked on.
    pub(crate) fn take(body: &mut BRep) -> Self {
        let given = body.clone();
        body.begin_history();
        Self {
            body: given,
            opened: body.step(),
        }
    }

    /// The body as it was given.
    pub(crate) fn body(&self) -> &BRep {
        &self.body
    }

    /// Tell the history of each body `feature` left, `result` and the
    /// others it served or rewrote, of the bodies it was given: this one
    /// and `others`. Where decisions are logged, a piece that stands where
    /// it stood is held to the geometry too
    /// (`popkern_bool::check_history`).
    pub(crate) fn answer(
        &self,
        feature: &Feature,
        result: &mut BRep,
        effects: &mut ExecuteSideEffects,
        others: &WorkingBodies,
        tolerance: &Tolerance,
    ) {
        let operation = feature.operation_label();
        let made_of = made_of(feature);
        let mut operands = vec![&self.body];
        operands.extend(others.iter().map(|(_, body)| body));
        let rewritten = effects.written_bodies.iter_mut().map(|(_, body)| body);
        let served = effects.served_bodies.iter_mut();
        for body in std::iter::once(result).chain(rewritten).chain(served) {
            match made_of {
                MadeOf::Recipe => *body = std::mem::take(body).as_made(),
                MadeOf::Bodies | MadeOf::MovedBodies => body.follow_history(&self.opened),
                MadeOf::Nothing => {}
            }
            match made_of {
                MadeOf::Bodies => {
                    popkern_bool::check_history(operation, body, &operands, tolerance);
                }
                _ => body.answer_for(operation, &operands),
            }
        }
    }
}

#[cfg(test)]
#[path = "replay_history_tests.rs"]
mod tests;
