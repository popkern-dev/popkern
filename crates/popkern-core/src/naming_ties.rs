//! What lies around a result's entities, and the numbers of those that
//! history gives one role (`naming_from_history`).
//!
//! Halves of a split face are pieces of one face, and the walls of a
//! pocket are all new: only what is around them tells them apart. They
//! are numbered in the order of what they meet, then of what that meets,
//! and so on; of two that still tie (halves of a symmetric cut), by which
//! way each faces against what it is a piece of; and only where that ties
//! too, by where they lie, the one place an edit upstream can still
//! renumber.

use std::collections::BTreeMap;

use slotmap::SecondaryMap;

use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{Point3, Vec3};
use crate::naming::{EntityName, NameId, RoleCategory};
use crate::naming_criteria::capture_face;
use crate::naming_from_history::name_of;
use crate::precision::EntityHandle;
use crate::topology::entity_history::Origin;
use crate::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle, VertexUse};

/// How often a tie looks one neighbour further.
const ROUNDS: usize = 16;

/// An entity's name but for its number.
pub(crate) struct Role {
    pub category: RoleCategory,
    pub ancestors: Vec<NameId>,
    /// What its name records it a piece of, all the way back.
    pub lineage: Vec<EntityName>,
}

/// An entity awaiting its number.
pub(crate) struct Pending {
    /// Which result it is of.
    pub body: usize,
    pub entity: EntityHandle,
    pub role: Role,
}

/// Which entities of a body meet.
pub(crate) struct Around {
    /// Each face's edges, one for each fin.
    face_edges: SecondaryMap<FaceHandle, Vec<EdgeHandle>>,
    /// Each edge's faces, one for each fin.
    edge_faces: SecondaryMap<EdgeHandle, Vec<FaceHandle>>,
    vertex_edges: SecondaryMap<VertexHandle, Vec<EdgeHandle>>,
    /// Each face's boundary loops of no edges.
    bare_loops: SecondaryMap<FaceHandle, usize>,
}

impl Around {
    pub(crate) fn of(body: &BRep) -> Self {
        let mut out = Self {
            face_edges: SecondaryMap::new(),
            edge_faces: SecondaryMap::new(),
            vertex_edges: SecondaryMap::new(),
            bare_loops: SecondaryMap::new(),
        };
        for (h, fin) in &body.half_edges {
            if let Some(f) = body.fin_face(h) {
                push(&mut out.face_edges, f, fin.edge);
                push(&mut out.edge_faces, fin.edge, f);
            }
        }
        for e in body.edges.keys() {
            if let Some((a, b)) = body.edge_vertices(e) {
                push(&mut out.vertex_edges, a, e);
                if a != b {
                    push(&mut out.vertex_edges, b, e);
                }
            }
        }
        for f in body.faces.keys() {
            out.bare_loops.insert(f, body.face_vertex_loops(f).len());
        }
        out
    }

    /// What `f`'s edges are, as `read` knows them, sorted, and its loops
    /// of no edges; `None` where `read` does not know one.
    pub(crate) fn boundary(
        &self,
        f: FaceHandle,
        read: impl Fn(EdgeHandle) -> Option<EntityHandle>,
    ) -> Option<(Vec<EntityHandle>, usize)> {
        let edges = list(&self.face_edges, f).iter().map(|&e| read(e));
        let mut edges: Vec<EntityHandle> = edges.collect::<Option<_>>()?;
        edges.sort_unstable();
        Some((edges, self.bare_loops.get(f).copied().unwrap_or_default()))
    }

    /// The role of an entity its history gives no ancestors.
    pub(crate) fn role_where_it_lies(&self, body: &BRep, entity: EntityHandle) -> Role {
        let (category, ancestors) = match entity {
            EntityHandle::Face(_) => (RoleCategory::Generated, Vec::new()),
            EntityHandle::Edge(e) => {
                let faces = list(&self.edge_faces, e);
                let category = if faces.len() > 2 {
                    RoleCategory::Contact
                } else {
                    RoleCategory::Intersection
                };
                (category, names(body, faces))
            }
            EntityHandle::Vertex(v) => match list(&self.vertex_edges, v) {
                [] => (RoleCategory::Contact, names(body, &faces_holding(body, v))),
                edges => (RoleCategory::Junction, names(body, edges)),
            },
        };
        Role {
            category,
            ancestors,
            lineage: Vec::new(),
        }
    }

    /// The faces across `f`'s edges.
    fn neighbours(&self, f: FaceHandle) -> impl Iterator<Item = FaceHandle> + '_ {
        list(&self.face_edges, f)
            .iter()
            .flat_map(|&e| list(&self.edge_faces, e))
            .copied()
            .filter(move |&g| g != f)
    }

    /// The faces that meet at the ends of `e`.
    fn at_ends(&self, body: &BRep, e: EdgeHandle) -> Vec<FaceHandle> {
        let ends = body.edge_vertices(e).map(|(a, b)| [a, b]);
        ends.into_iter()
            .flatten()
            .flat_map(|v| list(&self.vertex_edges, v))
            .flat_map(|&e| list(&self.edge_faces, e))
            .copied()
            .collect()
    }
}

fn push<K: slotmap::Key, V>(lists: &mut SecondaryMap<K, Vec<V>>, key: K, value: V) {
    match lists.get_mut(key) {
        Some(list) => list.push(value),
        None => {
            lists.insert(key, vec![value]);
        }
    }
}

fn list<K: slotmap::Key, V>(lists: &SecondaryMap<K, Vec<V>>, key: K) -> &[V] {
    lists.get(key).map_or(&[], Vec::as_slice)
}

/// The names of `entities`, in order, once each.
fn names<H: Copy + Into<EntityHandle>>(body: &BRep, entities: &[H]) -> Vec<NameId> {
    let named = entities.iter().filter_map(|&h| name_of(body, h.into()));
    let mut names: Vec<NameId> = named.collect();
    names.sort_unstable_by_key(|id| id.0);
    names.dedup();
    names
}

/// The faces a vertex of no edges is held by.
fn faces_holding(body: &BRep, v: VertexHandle) -> Vec<FaceHandle> {
    let loops = body.vertex_uses(v).into_iter().filter_map(|u| match u {
        VertexUse::Loop(l) => Some(l),
        VertexUse::Fan(_) | VertexUse::Wire(_) | VertexUse::Isolated(_) => None,
    });
    loops
        .filter_map(|l| body.loops.get(l))
        .map(|l| l.face)
        .collect()
}

/// What tells an entity from others of its role, most telling first.
type Mark = Vec<u32>;

/// Each of `pending`, entities of one kind, with its number among those
/// of its role and ancestors.
pub(crate) fn numbered(
    pending: Vec<Pending>,
    results: &[&BRep],
    around: &[Around],
    operands: &[&BRep],
) -> Vec<(Pending, u32)> {
    let mut groups: BTreeMap<(u8, Vec<u32>), Vec<Pending>> = BTreeMap::new();
    for p in pending {
        let ancestors = p.role.ancestors.iter().map(|id| id.0).collect();
        let key = (rank(p.role.category), ancestors);
        groups.entry(key).or_default().push(p);
    }
    let faces = groups
        .values()
        .any(|g| g.len() > 1 && matches!(g[0].entity, EntityHandle::Face(_)))
        .then(|| FaceMarks::of(&groups, results, around));
    let mut out = Vec::new();
    for (_, group) in groups {
        if group.len() == 1 {
            out.extend(group.into_iter().map(|p| (p, 0)));
            continue;
        }
        let mut marked: Vec<(Mark, u32, Point3, Pending)> = group
            .into_iter()
            .map(|p| {
                let (body, around) = (results[p.body], &around[p.body]);
                let mark = match p.entity {
                    EntityHandle::Face(f) => faces.iter().map(|m| m.at(p.body, f)).collect(),
                    EntityHandle::Edge(e) => {
                        let mut mark = marks(names(body, list(&around.edge_faces, e)));
                        mark.push(u32::MAX);
                        mark.extend(marks(names(body, &around.at_ends(body, e))));
                        mark
                    }
                    EntityHandle::Vertex(v) => marks(names(body, list(&around.vertex_edges, v))),
                };
                let turned = u32::from(faces_against(body, p.entity, operands));
                (mark, turned, place(body, p.entity), p)
            })
            .collect();
        marked.sort_by(|a, b| {
            (&a.0, a.1).cmp(&(&b.0, b.1)).then_with(|| {
                (a.2.x.total_cmp(&b.2.x))
                    .then(a.2.y.total_cmp(&b.2.y))
                    .then(a.2.z.total_cmp(&b.2.z))
            })
        });
        let numbered = marked.into_iter().zip(0..);
        out.extend(numbered.map(|((_, _, _, p), number)| (p, number)));
    }
    out
}

fn marks(names: Vec<NameId>) -> Mark {
    names.into_iter().map(|id| id.0).collect()
}

/// Every face of the results told apart by its role, then by its
/// neighbours', then by theirs, as far as that tells more.
struct FaceMarks(Vec<SecondaryMap<FaceHandle, u32>>);

impl FaceMarks {
    fn of(
        groups: &BTreeMap<(u8, Vec<u32>), Vec<Pending>>,
        results: &[&BRep],
        around: &[Around],
    ) -> Self {
        // A face that keeps its name is told by it, the others by their
        // role, and the new ones by their shape.
        let mut first: Vec<SecondaryMap<FaceHandle, Mark>> = results
            .iter()
            .map(|body| {
                let named = body.faces.iter();
                named
                    .map(|(f, face)| (f, vec![0, face.name.map_or(u32::MAX, |id| id.0)]))
                    .collect()
            })
            .collect();
        for (place, group) in groups.values().enumerate() {
            for p in group {
                if let EntityHandle::Face(f) = p.entity {
                    let shape = shape(results[p.body], f);
                    first[p.body].insert(f, vec![1, place as u32, shape]);
                }
            }
        }
        let (mut marks, mut apart) = ranked(&first);
        for _ in 0..ROUNDS {
            let next: Vec<SecondaryMap<FaceHandle, Mark>> = around
                .iter()
                .zip(&marks)
                .map(|(around, marks)| {
                    let looked = marks.iter().map(|(f, &own)| {
                        let met = around.neighbours(f).filter_map(|g| marks.get(g).copied());
                        let mut met: Vec<u32> = met.collect();
                        met.sort_unstable();
                        met.insert(0, own);
                        (f, met)
                    });
                    looked.collect()
                })
                .collect();
            let (finer, now) = ranked(&next);
            marks = finer;
            if now == apart {
                break;
            }
            apart = now;
        }
        Self(marks)
    }

    fn at(&self, body: usize, f: FaceHandle) -> u32 {
        self.0[body].get(f).copied().unwrap_or(u32::MAX)
    }
}

/// Each mark's place among all the marks there are, and how many there are.
fn ranked(marks: &[SecondaryMap<FaceHandle, Mark>]) -> (Vec<SecondaryMap<FaceHandle, u32>>, usize) {
    let mut all: Vec<&Mark> = marks.iter().flat_map(|m| m.values()).collect();
    all.sort_unstable();
    all.dedup();
    let place = |mark: &Mark| all.partition_point(|m| *m < mark) as u32;
    let places = marks
        .iter()
        .map(|m| m.iter().map(|(f, mark)| (f, place(mark))).collect())
        .collect();
    (places, all.len())
}

/// The order of the kinds of surface.
fn shape(body: &BRep, f: FaceHandle) -> u32 {
    let Some(surface) = body.faces.get(f).and_then(|face| face.surface.as_ref()) else {
        return u32::MAX;
    };
    match &surface.geometry {
        SurfaceGeometry::Plane { .. } => 0,
        SurfaceGeometry::Cylinder { .. } => 1,
        SurfaceGeometry::Cone { .. } => 2,
        SurfaceGeometry::Sphere { .. } => 3,
        SurfaceGeometry::Torus { .. } => 4,
        SurfaceGeometry::Nurbs(_) => 5,
        SurfaceGeometry::Gregory(_) => 6,
        SurfaceGeometry::PolyhedralSpline(_) => 7,
    }
}

/// Whether `entity`, a piece of an operand's face, faces the other way: of
/// the two faces a cut leaves on two pieces, one does.
fn faces_against(body: &BRep, entity: EntityHandle, operands: &[&BRep]) -> bool {
    let EntityHandle::Face(f) = entity else {
        return false;
    };
    let Origin::Piece(of) = body.origin(entity) else {
        return false;
    };
    let Some(at) = body.face_outer_loop_positions(f).first().copied() else {
        return false;
    };
    let ways = of.first().and_then(|source| {
        let operand = operands.iter().find(|b| b.identity() == source.body)?;
        let EntityHandle::Face(g) = source.entity else {
            return None;
        };
        Some((outward(body, f, &at)?, outward(operand, g, &at)?))
    });
    ways.is_some_and(|(own, its)| own.dot(&its) < 0.0)
}

/// The normal of `f` at `at`, as its orientation has it.
fn outward(body: &BRep, f: FaceHandle, at: &Point3) -> Option<Vec3> {
    let surface = body.faces.get(f)?.surface.as_ref()?;
    let (u, v) = project_point_to_uv(&surface.geometry, at)?;
    let normal = surface.geometry.normal_at(u, v);
    Some(if surface.orientation { normal } else { -normal })
}

/// Where `entity` lies, for the last tie.
fn place(body: &BRep, entity: EntityHandle) -> Point3 {
    let at = match entity {
        EntityHandle::Vertex(v) => body.vertices.get(v).map(|v| v.position),
        EntityHandle::Edge(e) => body
            .edges
            .get(e)
            .and_then(|e| e.curve.as_ref())
            .map(|c| c.geometry.point_at(0.5 * (c.t_start + c.t_end))),
        EntityHandle::Face(f) => capture_face(body, f).map(|c| c.centroid),
    };
    at.unwrap_or(Point3::new(0.0, 0.0, 0.0))
}

fn rank(category: RoleCategory) -> u8 {
    match category {
        RoleCategory::Modified => 0,
        RoleCategory::Generated => 1,
        RoleCategory::Lateral => 2,
        RoleCategory::Cap => 3,
        RoleCategory::Intersection => 4,
        RoleCategory::Junction => 5,
        RoleCategory::Contact => 6,
    }
}
