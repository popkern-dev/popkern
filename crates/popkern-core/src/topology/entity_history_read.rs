//! An operation's result read against its operands: where each entity
//! came from, and which of the operands' are gone
//! ([`super::entity_history`]).

use popkern_math::hash::FastHashSet;

use super::BRep;
use super::entity_history::{BodyIdentity, Origin, Source};
use crate::precision::EntityHandle;

impl BRep {
    /// What this body, the result of an operation on `operands`, is made
    /// of, and what became of them.
    pub fn history_of(&self, operands: &[&BRep]) -> EntityHistory {
        EntityHistory::read(self, operands)
    }
}

/// An operation's result read against its operands ([`BRep::history_of`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct EntityHistory {
    /// Each entity of the result with its origin, vertices, then edges,
    /// then faces, in slot order.
    pub origins: Vec<(EntityHandle, Origin)>,
    /// The operands' entities no entity of the result is a piece of, by
    /// operand.
    pub deleted: Vec<(usize, EntityHandle)>,
    /// Entities of the result that say nothing usable of where they came
    /// from: a face nobody stated, or a source that is of none of the
    /// operands (a step that was not followed).
    pub unstated: Vec<EntityHandle>,
}

impl EntityHistory {
    fn read(result: &BRep, operands: &[&BRep]) -> Self {
        let known: FastHashSet<BodyIdentity> = operands.iter().map(|b| b.identity()).collect();
        let mut out = Self::default();
        let mut survives: FastHashSet<Source> = FastHashSet::default();
        for entity in result.entities() {
            let origin = result.origin(entity);
            match &origin {
                Origin::Piece(of) => {
                    survives.extend(of.iter().copied());
                    if of.iter().any(|s| !known.contains(&s.body)) {
                        out.unstated.push(entity);
                    }
                }
                Origin::From(of) if of.iter().any(|s| !known.contains(&s.body)) => {
                    out.unstated.push(entity);
                }
                Origin::Unstated => out.unstated.push(entity),
                Origin::From(_) | Origin::Between | Origin::New => {}
            }
            out.origins.push((entity, origin));
        }
        for (k, operand) in operands.iter().enumerate() {
            let gone = operand
                .entities()
                .filter(|&e| !survives.contains(&operand.source(e)));
            out.deleted.extend(gone.map(|e| (k, e)));
        }
        out
    }
}
