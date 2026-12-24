//! Where a body's faces, edges and vertices came from
//! (docs/architecture/entity-history.md).
//!
//! Every body has an identity ([`BodyIdentity`]), and an entity is named
//! across bodies by its body's identity and its handle ([`Source`]). An
//! operation says of each entity it makes what it is ([`Origin`]): a
//! piece of old entities, or new because of them. An operation working in
//! place starts with [`BRep::begin_history`], one building a new body
//! needs no start; an operation made of steps joins them with
//! [`BRep::follow_history`]. [`BRep::history_of`] reads the result against
//! the operands.
//!
//! Origins are resolved as they are said: a piece of a piece of a face is
//! a piece of that face, so a body holds one origin for each live entity
//! at most, however many edits made it.

use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use popkern_math::hash::FastHashSet;
use slotmap::SecondaryMap;

use super::{BRep, EdgeHandle, FaceHandle, VertexHandle};
use crate::geometry::surface::SurfaceOnFace;
use crate::precision::EntityHandle;

/// Which body an entity is of. A clone shares it (the same handles name
/// the same entities) until one of them begins a new history.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BodyIdentity(u64);

impl BodyIdentity {
    fn fresh() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(1);
        Self(NEXT.fetch_add(1, Ordering::Relaxed))
    }
}

/// An entity of a body that went into an operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Source {
    /// The body.
    pub body: BodyIdentity,
    /// The entity.
    pub entity: EntityHandle,
}

/// What an entity is, in terms of the bodies an operation was given.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Origin {
    /// Part of each of these, or all of it: half of a split face, a face
    /// merged from two.
    Piece(Vec<Source>),
    /// New, because of these: a fillet's face from the edge it rounds,
    /// an offset face from the face it was moved from.
    From(Vec<Source>),
    /// An edge or vertex that is only where its neighbours meet.
    Between,
    /// New, of nothing that was there.
    New,
    /// Nobody said. Read as [`Origin::New`] and reported.
    Unstated,
}

/// A body's identity, and the identity its own entities are read under:
/// the body it was before the operation that is making it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Lineage {
    identity: BodyIdentity,
    before: BodyIdentity,
}

impl Default for Lineage {
    fn default() -> Self {
        let identity = BodyIdentity::fresh();
        Self {
            identity,
            before: identity,
        }
    }
}

/// Join `more` into `into`, each once, in order.
fn join(into: &mut Vec<Source>, more: &[Source]) {
    for s in more {
        if !into.contains(s) {
            into.push(*s);
        }
    }
}

/// The origin of one entity made of several: a piece if any was a piece
/// (what the others were made from no longer matters), else new because of
/// all of them.
fn merged<'a>(origins: impl IntoIterator<Item = &'a Origin>) -> Origin {
    let (mut pieces, mut causes) = (Vec::new(), Vec::new());
    let (mut new, mut between) = (false, false);
    for origin in origins {
        match origin {
            Origin::Piece(of) => join(&mut pieces, of),
            Origin::From(of) => join(&mut causes, of),
            Origin::New => new = true,
            Origin::Between => between = true,
            Origin::Unstated => {}
        }
    }
    if !pieces.is_empty() {
        Origin::Piece(pieces)
    } else if !causes.is_empty() {
        Origin::From(causes)
    } else if between {
        Origin::Between
    } else if new {
        Origin::New
    } else {
        Origin::Unstated
    }
}

/// A body's history without the body ([`BRep::step`]).
#[derive(Debug, Clone)]
pub struct HistoryStep {
    lineage: Lineage,
    vertices: Arc<SecondaryMap<VertexHandle, Origin>>,
    edges: Arc<SecondaryMap<EdgeHandle, Origin>>,
    faces: Arc<SecondaryMap<FaceHandle, Origin>>,
}

impl HistoryStep {
    /// Where the step had `entity` from.
    fn origin(&self, entity: EntityHandle) -> Origin {
        let said = match entity {
            EntityHandle::Vertex(h) => self.vertices.get(h),
            EntityHandle::Edge(h) => self.edges.get(h),
            EntityHandle::Face(h) => self.faces.get(h),
        };
        said.cloned().unwrap_or_else(|| {
            Origin::Piece(vec![Source {
                body: self.lineage.before,
                entity,
            }])
        })
    }

    /// `said` of the step's entities, said of the step's own sources.
    fn resolve(&self, said: Origin) -> Origin {
        let (of, piece) = match &said {
            Origin::Piece(of) => (of, true),
            Origin::From(of) => (of, false),
            Origin::Between | Origin::New | Origin::Unstated => return said,
        };
        let through: Vec<Origin> = of
            .iter()
            .map(|s| {
                if s.body == self.lineage.identity {
                    self.origin(s.entity)
                } else {
                    Origin::Piece(vec![*s])
                }
            })
            .collect();
        match merged(&through) {
            Origin::Piece(of) if !piece => Origin::From(of),
            Origin::Between | Origin::Unstated if !piece => Origin::New,
            origin => origin,
        }
    }
}

fn record_unstated(operation: &'static str, entities: Vec<EntityHandle>) {
    if !entities.is_empty() {
        crate::decision::emit(crate::decision::CoreDecision::HistoryUnstated {
            operation,
            entities,
        });
    }
}

impl BRep {
    /// This body's identity.
    pub fn identity(&self) -> BodyIdentity {
        self.lineage.identity
    }

    /// Start an operation that edits this body in place: from here on
    /// its entities are pieces of the body it is now, whatever was said of
    /// them before, and it has an identity of its own.
    pub fn begin_history(&mut self) {
        self.lineage = Lineage {
            identity: BodyIdentity::fresh(),
            before: self.lineage.identity,
        };
        self.vertices.forget_origins();
        self.edges.forget_origins();
        self.faces.forget_origins();
    }

    /// This body unchanged, as the result of an operation on it.
    #[must_use]
    pub fn as_result(mut self) -> Self {
        self.begin_history();
        self
    }

    /// Where `entity` came from; an entity nothing was said of is the
    /// body's own from before the operation.
    pub fn origin(&self, entity: EntityHandle) -> Origin {
        let said = match entity {
            EntityHandle::Vertex(h) => self.vertices.origin(h),
            EntityHandle::Edge(h) => self.edges.origin(h),
            EntityHandle::Face(h) => self.faces.origin(h),
        };
        said.cloned().unwrap_or_else(|| {
            Origin::Piece(vec![Source {
                body: self.lineage.before,
                entity,
            }])
        })
    }

    /// Say where `entity` came from; what was said of it before no
    /// longer stands.
    pub fn set_origin(&mut self, entity: impl Into<EntityHandle>, origin: Origin) {
        match entity.into() {
            EntityHandle::Vertex(h) => self.vertices.set_origin(h, origin),
            EntityHandle::Edge(h) => self.edges.set_origin(h, origin),
            EntityHandle::Face(h) => self.faces.set_origin(h, origin),
        }
    }

    /// `piece` is part of `whole`, an entity of this body: it comes from
    /// where `whole` does.
    pub fn split_from(&mut self, piece: impl Into<EntityHandle>, whole: impl Into<EntityHandle>) {
        let origin = self.origin(whole.into());
        self.set_origin(piece, origin);
    }

    /// `kept` takes in `gone`, an entity of this body about to be
    /// removed: it comes from where both do.
    pub fn merge_into(&mut self, kept: impl Into<EntityHandle>, gone: impl Into<EntityHandle>) {
        let kept = kept.into();
        let origin = self.joined([kept, gone.into()]);
        self.set_origin(kept, origin);
    }

    /// The entities of the operands that `causes`, entities of this body,
    /// come from: what a new entity made because of them is
    /// [`Origin::From`]. Read before the causes are removed.
    pub fn sources_of(&self, causes: impl IntoIterator<Item = EntityHandle>) -> Vec<Source> {
        let mut out = Vec::new();
        for cause in causes {
            if let Origin::Piece(of) | Origin::From(of) = self.origin(cause) {
                join(&mut out, &of);
            }
        }
        out
    }

    /// `entity` was made because of `causes`, entities of this body.
    pub fn made_from(
        &mut self,
        entity: impl Into<EntityHandle>,
        causes: impl IntoIterator<Item = EntityHandle>,
    ) {
        let sources = self.sources_of(causes);
        let origin = if sources.is_empty() {
            Origin::New
        } else {
            Origin::From(sources)
        };
        self.set_origin(entity, origin);
    }

    /// `entity` is a copy or a piece of `original`, an entity of
    /// `operand`, in a body being built.
    pub fn taken_from(
        &mut self,
        entity: impl Into<EntityHandle>,
        operand: &BRep,
        original: impl Into<EntityHandle>,
    ) {
        let source = operand.source(original);
        self.set_origin(entity, Origin::Piece(vec![source]));
    }

    /// `entity` of this body, as a later body refers to it.
    pub fn source(&self, entity: impl Into<EntityHandle>) -> Source {
        Source {
            body: self.lineage.identity,
            entity: entity.into(),
        }
    }

    /// Whether this body was made from `operand` in place, keeping its
    /// handles ([`Self::begin_history`]).
    pub fn made_of(&self, operand: &BRep) -> bool {
        self.lineage.before == operand.lineage.identity
    }

    /// Whether this body has `entity`.
    pub fn holds(&self, entity: EntityHandle) -> bool {
        match entity {
            EntityHandle::Vertex(h) => self.vertices.contains_key(h),
            EntityHandle::Edge(h) => self.edges.contains_key(h),
            EntityHandle::Face(h) => self.faces.contains_key(h),
        }
    }

    /// The origin of one entity made of `parts`.
    pub fn joined(&self, parts: impl IntoIterator<Item = EntityHandle>) -> Origin {
        let origins: Vec<Origin> = parts.into_iter().map(|e| self.origin(e)).collect();
        merged(&origins)
    }

    /// The entities of this body whose origin is no answer about
    /// `operands`: unstated, or said of a body that is none of them.
    pub fn unstated(&self, operands: &[&BRep]) -> Vec<EntityHandle> {
        let known = |s: &Source| operands.iter().any(|b| b.identity() == s.body);
        self.entities()
            .filter(|&e| match self.origin(e) {
                Origin::Piece(of) | Origin::From(of) => !of.iter().all(known),
                Origin::Between | Origin::New => false,
                Origin::Unstated => true,
            })
            .collect()
    }

    /// In a build with checks on ([`crate::euler::CHECKING`]), record
    /// every entity this result of `operation` on `operands` does not
    /// answer for ([`Self::unstated`]).
    pub fn answer_for(&self, operation: &'static str, operands: &[&BRep]) {
        if crate::euler::CHECKING {
            record_unstated(operation, self.unstated(operands));
        }
    }

    /// In a build with checks on, record the entities the operation at
    /// `site` served without saying where they came from at all.
    pub(crate) fn answer_somehow(&self, site: &'static str) {
        if crate::euler::CHECKING {
            let silent = self
                .entities()
                .filter(|&e| self.origin(e) == Origin::Unstated);
            record_unstated(site, silent.collect());
        }
    }

    /// Every entity of this body is new.
    pub(crate) fn state_new(&mut self) {
        let entities: Vec<EntityHandle> = self.entities().collect();
        for entity in entities {
            self.set_origin(entity, Origin::New);
        }
    }

    /// `entity` is a piece of `source` too.
    pub fn also_piece_of(&mut self, entity: impl Into<EntityHandle>, source: Source) {
        let entity = entity.into();
        let origin = merged([&self.origin(entity), &Origin::Piece(vec![source])]);
        self.set_origin(entity, origin);
    }

    /// What this body says of its entities, kept cheaply (the origins are
    /// shared) for a later step made from it to be read through
    /// ([`Self::follow_history`]) once the body itself is consumed.
    pub fn step(&self) -> HistoryStep {
        HistoryStep {
            lineage: self.lineage,
            vertices: self.vertices.origins(),
            edges: self.edges.origins(),
            faces: self.faces.origins(),
        }
    }

    /// This body's origins said of what `step` was made from: every
    /// entity of `step` this body names as a source is replaced by where
    /// `step` had it from. An operation built of several calls each
    /// `follow`s its steps, and answers for its own operands.
    pub fn follow_history(&mut self, step: &HistoryStep) {
        let entities: Vec<EntityHandle> = self.entities().collect();
        for entity in entities {
            let said = self.origin(entity);
            let origin = step.resolve(said);
            self.set_origin(entity, origin);
        }
    }

    /// This body, made from `step` by a call that answers for `step`,
    /// answering for what `step` was made from
    /// ([`Self::follow_history`]).
    #[must_use]
    pub fn after(mut self, step: &BRep) -> Self {
        self.follow_history(&step.step());
        self
    }

    /// Every entity nobody has said the origin of was made because of
    /// `causes`: said by a stage that did all its work for one reason.
    pub fn rest_made_from(&mut self, causes: &[Source]) {
        let origin = if causes.is_empty() {
            Origin::New
        } else {
            Origin::From(causes.to_vec())
        };
        let rest: Vec<EntityHandle> = self
            .entities()
            .filter(|&e| self.origin(e) == Origin::Unstated)
            .collect();
        for entity in rest {
            self.set_origin(entity, origin.clone());
        }
    }

    /// Give `face` another surface in its place (a fillet of another
    /// radius, a wall moved out): it is made from what it was.
    pub fn resurface(&mut self, face: FaceHandle, surface: SurfaceOnFace) {
        let was = self.sources_of([face.into()]);
        self.set_face_surface(face, Some(surface));
        let origin = if was.is_empty() {
            Origin::New
        } else {
            Origin::From(was)
        };
        self.set_origin(face, origin);
    }

    /// Every entity of this body is new: a tool an operation made for
    /// itself (a half-space, a bore's cutter), none of its operands.
    #[must_use]
    pub fn as_made(mut self) -> Self {
        self.state_new();
        self
    }

    /// Every vertex, edge and face.
    fn entities(&self) -> impl Iterator<Item = EntityHandle> + '_ {
        let vertices = self.vertices.keys().map(EntityHandle::Vertex);
        let edges = self.edges.keys().map(EntityHandle::Edge);
        let faces = self.faces.keys().map(EntityHandle::Face);
        vertices.chain(edges).chain(faces)
    }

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

#[cfg(test)]
#[path = "entity_history_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "entity_history_glue_tests.rs"]
mod glue_tests;
