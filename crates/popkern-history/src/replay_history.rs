//! What each kind of feature says of where its result came from
//! (PK-1426): every face, edge and vertex of a body a feature serves is a
//! piece of the bodies the feature was given, made from entities of them,
//! or new.
//!
//! A feature's executor works on the body it is given in one step or
//! several. [`Given::take`] opens a history on that body before it runs,
//! and [`Given::answer`] tells each served body's of the bodies as they
//! were given. An entity left unsaid is named as a new one, with a warning
//! on the feature's report (`HistoryUnstated`), in every build.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::topology::entity_history::HistoryStep;

use crate::feature::Feature;
use crate::node::BodyId;
use crate::replay_side_effects::ExecuteSideEffects;
use crate::working_bodies::WorkingBodies;

/// What a kind of feature makes its result of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MadeOf {
    /// Of a recipe: nothing of the result is of a body it was given.
    Recipe,
    /// Of the body it works on, drawn out into another: it names the
    /// result as it draws it.
    Drawn,
    /// The same, its faces standing for those of the body only to within
    /// the size of its cells.
    Approximated,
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
        Feature::Extrude { .. } => MadeOf::Drawn,
        Feature::Generative { .. } => MadeOf::Approximated,
        Feature::Fillet { .. }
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

/// The other bodies `feature` reads, by its own list.
fn tools(feature: &Feature) -> impl Iterator<Item = &BodyId> {
    let bodies: &[BodyId] = match feature {
        Feature::Boolean { tool_body, .. } => std::slice::from_ref(tool_body),
        Feature::Imprint { tool, .. } => std::slice::from_ref(tool),
        Feature::SeparatePieces { source, .. } => std::slice::from_ref(source),
        Feature::Split { tools, .. } | Feature::NaryBoolean { tools, .. } => tools,
        _ => &[],
    };
    bodies.iter()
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

    /// The bodies `feature` was given: the one its result goes on from,
    /// whose names it keeps, then the `others`.
    pub(crate) fn operands<'a>(
        &'a self,
        feature: &Feature,
        others: &'a WorkingBodies,
    ) -> Vec<&'a BRep> {
        let mut operands = vec![&self.body];
        // Pieces taken out of another body go on from that one.
        if let Feature::SeparatePieces { source, .. } = feature {
            operands.splice(0..0, others.get(source));
        }
        for (_, body) in others.iter() {
            if operands.iter().all(|b| b.identity() != body.identity()) {
                operands.push(body);
            }
        }
        operands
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
        let operands = self.operands(feature, others);
        // A feature that serves its bodies apart left this one as it was.
        let own = effects.served_bodies.is_empty().then_some(result);
        let rewritten = effects.written_bodies.iter_mut().map(|(_, body)| body);
        let served = effects.served_bodies.iter_mut();
        for body in own.into_iter().chain(rewritten).chain(served) {
            match made_of {
                MadeOf::Recipe => *body = std::mem::take(body).as_made(),
                MadeOf::Drawn | MadeOf::Approximated | MadeOf::Bodies | MadeOf::MovedBodies => {
                    body.follow_history(&self.opened)
                }
                MadeOf::Nothing => {}
            }
            match made_of {
                MadeOf::Drawn | MadeOf::Bodies => {
                    let used: Vec<&BRep> = std::iter::once(&self.body)
                        .chain(tools(feature).filter_map(|b| others.get(b)))
                        .collect();
                    popkern_bool::check_history(operation, body, &used, tolerance);
                    if !popkern_core::euler::CHECKING {
                        body.record_unanswered(operation, &used);
                    }
                }
                MadeOf::Approximated | MadeOf::Recipe | MadeOf::MovedBodies | MadeOf::Nothing => {
                    body.record_unanswered(operation, &operands)
                }
            }
        }
    }
}

#[cfg(test)]
#[path = "replay_history_tests.rs"]
mod tests;
