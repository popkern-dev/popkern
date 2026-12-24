//! The one place an operation's result gets its names
//! (docs/architecture/entity-history.md §4.5).
//!
//! A result says of each face, edge and vertex where it came from
//! (`topology::entity_history`), and its name follows from that alone,
//! never from where it lies:
//!
//! - an entity of the body the operation worked on that is still whole,
//!   with the boundary it had, keeps its name, wherever it now stands;
//! - a piece of an entity is `Modified`, with the names of everything it
//!   is a piece of as ancestors;
//! - an entity made from others is `Generated`, with their names as
//!   ancestors (a fillet's strip is named by the edge it rounds);
//! - an edge that is only where its faces meet is their `Intersection`, a
//!   vertex where edges meet their `Junction`, and either, where a body
//!   only touches itself, a `Contact`;
//! - a face of nothing that was there is `Generated`, with no ancestors.
//!
//! Entities one rule gives the same role and ancestors are numbered by
//! what lies around them (`naming_ties`).

use popkern_math::hash::{FastHashMap, FastHashSet};

use crate::naming::{EntityName, EntityRole, NameId, NamePool, OperationId, RoleCategory};
use crate::naming_criteria::{GeometricCriteria, capture_edge, capture_face, capture_vertex};
use crate::naming_ties::{Around, Pending, Role, numbered};
use crate::precision::EntityHandle;
use crate::topology::BRep;
use crate::topology::entity_history::{BodyIdentity, Origin, Source};

/// Name every face, edge and vertex of `results`, the bodies one
/// operation left of `operands`, the body it worked on first. The names
/// are distinct over all of `results`.
///
/// Each result's history must be told of `operands`
/// ([`BRep::unstated`] is empty); an entity whose history is not is named
/// as a new one.
pub fn name_from_history(results: &mut [&mut BRep], operands: &[&BRep], operation: OperationId) {
    let pool = operands
        .first()
        .map(|body| body.name_pool.clone())
        .unwrap_or_default();
    let mut naming = Naming {
        operands,
        index_of: operands
            .iter()
            .enumerate()
            .map(|(k, body)| (body.identity(), k))
            .collect(),
        operation,
        pool,
        used: FastHashSet::default(),
        pieces: FastHashMap::default(),
    };
    let around: Vec<Around> = results.iter().map(|body| Around::of(body)).collect();
    for body in results.iter() {
        naming.count_pieces(body);
    }
    let kept: Vec<Kept> = results
        .iter()
        .zip(&around)
        .map(|(body, around)| naming.keep(body, around))
        .collect();
    // Every kept name is taken before the first new one is made.
    for (body, kept) in results.iter_mut().zip(&kept) {
        for (&entity, &id) in kept {
            naming.used.insert(id);
            set_name(body, entity, id);
        }
    }
    naming.know_sources(results);
    // Faces first: edges are named by them, and vertices by edges.
    naming.name_all(results, &around, &kept, |b| {
        b.faces.keys().map(EntityHandle::Face).collect()
    });
    naming.name_all(results, &around, &kept, |b| {
        b.edges.keys().map(EntityHandle::Edge).collect()
    });
    naming.name_all(results, &around, &kept, |b| {
        b.vertices.keys().map(EntityHandle::Vertex).collect()
    });
    for body in results.iter_mut() {
        body.name_pool = naming.pool.clone();
        crate::naming_lineage::prune_unreadable_lineage(body);
    }
}

/// Entities that keep the name they had.
type Kept = FastHashMap<EntityHandle, NameId>;

struct Naming<'a> {
    operands: &'a [&'a BRep],
    index_of: FastHashMap<BodyIdentity, usize>,
    operation: OperationId,
    /// The results' pool: the first operand's, grown.
    pool: NamePool,
    /// The names in use on the results.
    used: FastHashSet<NameId>,
    /// How many pieces of each operand entity the results hold.
    pieces: FastHashMap<Source, usize>,
}

impl Naming<'_> {
    fn count_pieces(&mut self, body: &BRep) {
        for entity in body.entities() {
            if let Origin::Piece(of) = body.origin(entity) {
                for source in of {
                    *self.pieces.entry(source).or_default() += 1;
                }
            }
        }
    }

    /// The entities of `body` that are entities of the body the operation
    /// worked on, whole and with the boundary they had there.
    fn keep(&self, body: &BRep, around: &Around) -> Kept {
        let Some(worked_on) = self.operands.first() else {
            return Kept::default();
        };
        let worked_on_around = Around::of(worked_on);
        let whole = |entity: EntityHandle| -> Option<(EntityHandle, NameId)> {
            let Origin::Piece(of) = body.origin(entity) else {
                return None;
            };
            let [source] = of[..] else {
                return None;
            };
            let whole = source.body == worked_on.identity() && self.pieces.get(&source) == Some(&1);
            let name = whole.then(|| name_of(worked_on, source.entity)).flatten()?;
            Some((source.entity, name))
        };
        let mut was: FastHashMap<EntityHandle, EntityHandle> = FastHashMap::default();
        let mut kept = Kept::default();
        for v in body.vertices.keys() {
            if let Some((source, name)) = whole(v.into()) {
                was.insert(v.into(), source);
                kept.insert(v.into(), name);
            }
        }
        for e in body.edges.keys() {
            let Some((EntityHandle::Edge(source), name)) = whole(e.into()) else {
                continue;
            };
            let ends = body.edge_vertices(e).map(|(a, b)| [a, b]);
            let ends = ends.and_then(|ends| {
                let [a, b] = ends.map(|v| was.get(&v.into()).copied());
                Some(unordered([a?, b?]))
            });
            let had = worked_on.edge_vertices(source);
            if ends.is_some() && ends == had.map(|(a, b)| unordered([a.into(), b.into()])) {
                was.insert(e.into(), source.into());
                kept.insert(e.into(), name);
            }
        }
        for f in body.faces.keys() {
            let Some((EntityHandle::Face(source), name)) = whole(f.into()) else {
                continue;
            };
            let bounds = around.boundary(f, |e| was.get(&e.into()).copied());
            if bounds.is_some() && bounds == worked_on_around.boundary(source, |e| Some(e.into())) {
                kept.insert(f.into(), name);
            }
        }
        kept
    }

    /// Take the names of all that `results` come from into the pool, in the
    /// order of the operands and of their entities: a name's place in the
    /// pool, which orders ancestors and settles ties, is then the same
    /// however the results are stored.
    fn know_sources(&mut self, results: &[&mut BRep]) {
        let mut sources: Vec<Source> = Vec::new();
        for body in results.iter() {
            for entity in body.entities() {
                match body.origin(entity) {
                    Origin::Piece(of) | Origin::From(of) => sources.extend(of),
                    Origin::Between | Origin::New | Origin::Unstated => {}
                }
            }
        }
        for (k, entity) in self.in_order(&sources) {
            self.known(k, entity);
        }
    }

    /// `sources` in the order of the operands and of their entities, once
    /// each.
    fn in_order(&self, sources: &[Source]) -> Vec<(usize, EntityHandle)> {
        let mut out: Vec<(usize, EntityHandle)> = sources
            .iter()
            .filter_map(|s| Some((*self.index_of.get(&s.body)?, s.entity)))
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The name of operand `k`'s `entity` in the results' pool.
    fn known(&mut self, k: usize, entity: EntityHandle) -> Option<NameId> {
        let operand = self.operands[k];
        match name_of(operand, entity) {
            // The pool grew from the first operand's: its ids stand.
            Some(id) if k == 0 => Some(id),
            Some(id) => self.pool.import(&operand.name_pool, id),
            None => Some(self.pool.intern(stand_in(operand, entity), None)),
        }
    }

    /// The names of `sources` in the results' pool, in the order of the
    /// operands and of their entities, once each, and their lineage.
    fn names_of(&mut self, sources: &[Source]) -> (Vec<NameId>, Vec<EntityName>) {
        let (mut names, mut lineage) = (Vec::new(), Vec::new());
        for (k, entity) in self.in_order(sources) {
            let operand = self.operands[k];
            if let Some(id) = name_of(operand, entity) {
                lineage.extend(operand.name_pool.get(id).cloned());
                lineage.extend(operand.name_pool.ancestry(id));
            }
            let name = self.known(k, entity);
            names.extend(name.filter(|id| !names.contains(id)));
        }
        (names, lineage)
    }

    /// How `entity` of `body` is named, its number apart: by its history,
    /// or by what meets at it where that is all it is.
    fn role_of(&mut self, body: &BRep, around: &Around, entity: EntityHandle) -> Role {
        let (category, of) = match body.origin(entity) {
            Origin::Piece(of) => (RoleCategory::Modified, of),
            Origin::From(of) => (RoleCategory::Generated, of),
            Origin::Between | Origin::New | Origin::Unstated => {
                (RoleCategory::Generated, Vec::new())
            }
        };
        let (ancestors, mut lineage) = self.names_of(&of);
        if ancestors.is_empty() {
            return around.role_where_it_lies(body, entity);
        }
        if category != RoleCategory::Modified {
            // Made because of them, not a piece of them.
            lineage.clear();
        }
        Role {
            category,
            ancestors,
            lineage,
        }
    }

    /// Name the entities `of` picks of each result, those of `kept` apart.
    fn name_all(
        &mut self,
        results: &mut [&mut BRep],
        around: &[Around],
        kept: &[Kept],
        of: impl Fn(&BRep) -> Vec<EntityHandle>,
    ) {
        let mut pending = Vec::new();
        for (k, body) in results.iter().enumerate() {
            for entity in of(body) {
                if !kept[k].contains_key(&entity) {
                    let role = self.role_of(body, &around[k], entity);
                    pending.push(Pending {
                        body: k,
                        entity,
                        role,
                    });
                }
            }
        }
        let bodies: Vec<&BRep> = results.iter().map(|body| &**body).collect();
        let numbered = numbered(pending, &bodies, around, self.operands);
        for (p, number) in numbered {
            let body = &mut *results[p.body];
            let id = self.mint(p.role, number, criteria_of(body, p.entity));
            set_name(body, p.entity, id);
        }
    }

    /// The name of the entity numbered `number` of those of its `role`,
    /// past any an earlier step of the operation left in use.
    fn mint(&mut self, role: Role, number: u32, criteria: Option<GeometricCriteria>) -> NameId {
        let mut name = EntityName {
            operation: self.operation,
            role: EntityRole {
                category: role.category,
                index: number,
            },
            ancestors: role.ancestors,
        };
        let taken = |name: &EntityName| {
            self.pool
                .find(name)
                .is_some_and(|id| self.used.contains(&id))
        };
        while taken(&name) {
            name.role.index += 1;
        }
        let id = self.pool.intern(name, criteria);
        self.used.insert(id);
        self.pool.add_lineage(id, role.lineage);
        id
    }
}

fn unordered([a, b]: [EntityHandle; 2]) -> [EntityHandle; 2] {
    if a <= b { [a, b] } else { [b, a] }
}

/// The name `entity` of `body` carries.
pub(crate) fn name_of(body: &BRep, entity: EntityHandle) -> Option<NameId> {
    match entity {
        EntityHandle::Vertex(h) => body.vertices.get(h)?.name,
        EntityHandle::Edge(h) => body.edges.get(h)?.name,
        EntityHandle::Face(h) => body.faces.get(h)?.name,
    }
}

fn set_name(body: &mut BRep, entity: EntityHandle, name: NameId) {
    match entity {
        EntityHandle::Vertex(h) => body.set_vertex_name(h, Some(name)),
        EntityHandle::Edge(h) => body.set_edge_name(h, Some(name)),
        EntityHandle::Face(h) => body.set_face_name(h, Some(name)),
    }
}

fn criteria_of(body: &BRep, entity: EntityHandle) -> Option<GeometricCriteria> {
    match entity {
        EntityHandle::Vertex(h) => capture_vertex(body, h).map(GeometricCriteria::Vertex),
        EntityHandle::Edge(h) => capture_edge(body, h).map(GeometricCriteria::Edge),
        EntityHandle::Face(h) => capture_face(body, h).map(GeometricCriteria::Face),
    }
}

/// A name for an operand entity that has none: its place in the operand.
fn stand_in(operand: &BRep, entity: EntityHandle) -> EntityName {
    let (category, at) = match entity {
        EntityHandle::Vertex(h) => (
            RoleCategory::Junction,
            operand.vertices.keys().position(|k| k == h),
        ),
        EntityHandle::Edge(h) => (
            RoleCategory::Lateral,
            operand.edges.keys().position(|k| k == h),
        ),
        EntityHandle::Face(h) => (
            RoleCategory::Generated,
            operand.faces.keys().position(|k| k == h),
        ),
    };
    EntityName {
        operation: OperationId(0),
        role: EntityRole {
            category,
            index: at.unwrap_or_default() as u32,
        },
        ancestors: Vec::new(),
    }
}

#[cfg(test)]
#[path = "naming_from_history_tests.rs"]
mod tests;
