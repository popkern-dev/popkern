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

use slotmap::SecondaryMap;

pub use super::entity_history_read::EntityHistory;
use super::entity_table::Said;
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
    /// merged from two, a wall tilted where it stands.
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
    vertices: Arc<SecondaryMap<VertexHandle, Said>>,
    edges: Arc<SecondaryMap<EdgeHandle, Said>>,
    faces: Arc<SecondaryMap<FaceHandle, Said>>,
}

impl HistoryStep {
    /// Where the step had `entity` from.
    fn origin(&self, entity: EntityHandle) -> Origin {
        let said = match entity {
            EntityHandle::Vertex(h) => self.vertices.get(h),
            EntityHandle::Edge(h) => self.edges.get(h),
            EntityHandle::Face(h) => self.faces.get(h),
        };
        said.map(Said::origin).unwrap_or_else(|| {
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

    /// This body as one of several made at once from the same bodies: its
    /// entities come from where they did, and a later body refers to them
    /// as this body's, not another's.
    #[must_use]
    pub fn set_apart(mut self) -> Self {
        self.lineage.identity = BodyIdentity::fresh();
        self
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
        said.unwrap_or_else(|| {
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
        let said = Said::PieceOf(operand.source(original));
        match entity.into() {
            EntityHandle::Vertex(h) => self.vertices.set_origin(h, said),
            EntityHandle::Edge(h) => self.edges.set_origin(h, said),
            EntityHandle::Face(h) => self.faces.set_origin(h, said),
        }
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

    /// Give `face` another surface in its place (a wall tilted by a
    /// draft, a fillet taken to another radius): it is still that face.
    pub fn resurface(&mut self, face: FaceHandle, surface: SurfaceOnFace) {
        let origin = self.origin(face.into());
        self.set_face_surface(face, Some(surface));
        self.set_origin(face, origin);
    }

    /// This body as a second one beside the body it was made from (a
    /// shell's inside): each piece of that body is made from it instead.
    #[must_use]
    pub fn as_derived(mut self) -> Self {
        let entities: Vec<EntityHandle> = self.entities().collect();
        for entity in entities {
            if let Origin::Piece(of) = self.origin(entity) {
                self.set_origin(entity, Origin::From(of));
            }
        }
        self
    }

    /// Every face of this body, a tool made to stand for `source`'s side
    /// of space, is a piece of it; its edges and vertices are new.
    #[must_use]
    pub fn standing_for(self, source: Source) -> Self {
        let mut tool = self.as_made();
        let faces: Vec<FaceHandle> = tool.faces.keys().collect();
        for face in faces {
            tool.set_origin(face, Origin::Piece(vec![source]));
        }
        tool
    }

    /// `source` was closed up to nothing, not joined to what it was
    /// merged into to be rid of it: nothing left is a piece of it.
    pub fn nothing_left_of(&mut self, source: Source) {
        let entities: Vec<EntityHandle> = self.entities().collect();
        for entity in entities {
            if let Origin::Piece(mut of) = self.origin(entity)
                && of.len() > 1
                && of.contains(&source)
            {
                of.retain(|s| *s != source);
                self.set_origin(entity, Origin::Piece(of));
            }
        }
    }

    /// Every entity of this body is new: a tool an operation made for
    /// itself (a half-space, a bore's cutter), none of its operands.
    #[must_use]
    pub fn as_made(mut self) -> Self {
        self.state_new();
        self
    }

    /// Every vertex, edge and face.
    pub(crate) fn entities(&self) -> impl Iterator<Item = EntityHandle> + '_ {
        let vertices = self.vertices.keys().map(EntityHandle::Vertex);
        let edges = self.edges.keys().map(EntityHandle::Edge);
        let faces = self.faces.keys().map(EntityHandle::Face);
        vertices.chain(edges).chain(faces)
    }
}

#[cfg(test)]
#[path = "entity_history_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "entity_history_glue_tests.rs"]
mod glue_tests;
