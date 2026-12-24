//! Whether a result's own account of where its entities came from
//! (`popkern_core::topology::entity_history`) is right.
//!
//! Every entity must have an answer said of the operands
//! ([`BRep::answer_for`]); this is asked of every result in
//! a build with checks on (`popkern_core::euler::CHECKING`).
//! Where decisions are logged (the corpus), each answer "a piece of" is
//! also held to the geometry, which reads the relation without knowing
//! how the result was made: a face's or edge's inner point lies on every
//! entity it is said to be a piece of, on no other it could be a piece
//! of, and a vertex stands where its source does. A disagreement is
//! recorded ([`HistoryDisagreement`]) and changes nothing.

use std::f64::consts::TAU;

use popkern_core::geometry::curve::{CurveEval, CurveGeometry};
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::precision::EntityHandle;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::entity_history::Origin;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

use crate::decision::BoolDecision;
use crate::entity_lineage::{
    contains, foot, in_range, interior_point, interior_point_where, lies_on, padded, parallel,
};

/// How an account and the geometry differ.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mismatch {
    /// Said to be a piece of an entity it does not lie on.
    NotThere,
    /// Lies on an entity it is not said to be a piece of.
    NotSaid,
}

/// One entity whose account the geometry contradicts.
#[derive(Debug, Clone, Copy)]
pub struct HistoryDisagreement {
    /// The operation.
    pub operation: &'static str,
    /// The result's entity.
    pub entity: EntityHandle,
    /// The operand of the entity they differ about.
    pub operand: usize,
    /// That entity.
    pub source: EntityHandle,
    /// How they differ.
    pub mismatch: Mismatch,
    /// Where the geometry was read.
    pub at: Point3,
}

impl std::fmt::Display for HistoryDisagreement {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let how = match self.mismatch {
            Mismatch::NotThere => "not on",
            Mismatch::NotSaid => "not said a piece of",
        };
        write!(
            f,
            "{} {:?} {how} {:?} of operand {} at {:?}",
            self.operation, self.entity, self.source, self.operand, self.at
        )
    }
}

/// Hold `result`'s account of itself to `operands` (module docs).
pub(crate) fn check(operation: &'static str, result: &BRep, operands: &[&BRep], tol: &Tolerance) {
    result.answer_for(operation, operands);
    if popkern_core::euler::CHECKING && crate::complex_shadow::log_enabled() {
        for found in disagreements(operation, result, operands, tol) {
            popkern_core::decision::emit(BoolDecision::HistoryDisagreement(found));
        }
    }
}

/// Say each entity of `result`, one operand served whole, a piece of the
/// other operands' entities it lies on: a shortcut that found the bodies
/// coincident by where they lie, and built nothing, has no other source.
pub(crate) fn say_where_it_lies(result: &mut BRep, operands: &[&BRep], tol: &Tolerance) {
    for d in disagreements("containment", result, operands, tol) {
        if d.mismatch == Mismatch::NotSaid {
            result.also_piece_of(d.entity, operands[d.operand].source(d.source));
        }
    }
}

/// Every entity of `result` whose account the geometry contradicts.
pub(crate) fn disagreements(
    operation: &'static str,
    result: &BRep,
    operands: &[&BRep],
    tol: &Tolerance,
) -> Vec<HistoryDisagreement> {
    // The naming's own match tolerance.
    let on = 10.0 * tol.linear();
    let boxes = Boxes::new(operands, on);
    let mut out = Vec::new();
    // Where each operand entity is said to go on, to know pieces that
    // touch (each a piece of its own operand's) from an account cut short.
    let mut taken: Vec<((usize, EntityHandle), Point3)> = Vec::new();
    let mut compare = |entity: EntityHandle, lies: Vec<(usize, EntityHandle)>, at: Point3| {
        // Only a piece claims to lie anywhere; an entity made new may
        // still run along an operand's (a cut's rim on an old edge).
        let Origin::Piece(said) = result.origin(entity) else {
            return;
        };
        let said: Vec<(usize, EntityHandle)> = said
            .iter()
            .filter_map(|s| {
                let k = operands.iter().position(|b| b.identity() == s.body)?;
                Some((k, s.entity))
            })
            .collect();
        taken.extend(said.iter().map(|&s| (s, at)));
        let missing = said.iter().filter(|&&(k, source)| {
            !lies.contains(&(k, source)) && !meet(result, entity, operands[k], source, on)
        });
        let missing = missing.map(|s| (*s, Mismatch::NotThere));
        let extra = lies.iter().filter(|s| !said.contains(s));
        let extra = extra.map(|s| (*s, Mismatch::NotSaid));
        for ((operand, source), mismatch) in missing.chain(extra) {
            out.push(HistoryDisagreement {
                operation,
                entity,
                operand,
                source,
                mismatch,
                at,
            });
        }
    };
    for face in result.faces.keys() {
        if let Some((point, normal)) = interior_point(result, face) {
            let lies = boxes.faces_holding(result, face, (&point, &normal), on);
            compare(face.into(), lies, point);
        }
    }
    for edge in result.edges.keys() {
        if let Some((point, lies)) = boxes.edges_holding(result, edge, on) {
            compare(edge.into(), lies, point);
        }
    }
    for (vertex, data) in &result.vertices {
        let lies = boxes.vertices_at(&data.position, on);
        compare(vertex.into(), lies, data.position);
    }
    out.retain(|d| {
        let beside = |(s, at): &((usize, EntityHandle), Point3)| {
            *s == (d.operand, d.source) && at.distance_to(&d.at) <= on
        };
        d.mismatch == Mismatch::NotThere || !taken.iter().any(beside)
    });
    out
}

/// Whether `entity` of `result` and `source` of `operand` share a stretch
/// anywhere: an entity merged of several pieces lies on each of its
/// sources somewhere, seldom at its middle. Read at points of either on
/// the other.
fn meet(
    result: &BRep,
    entity: EntityHandle,
    operand: &BRep,
    source: EntityHandle,
    on: f64,
) -> bool {
    match (entity, source) {
        (EntityHandle::Face(f), EntityHandle::Face(g)) => {
            face_runs_on(result, f, operand, g, on).is_some()
                || face_runs_on(operand, g, result, f, on).is_some()
        }
        (EntityHandle::Edge(e), EntityHandle::Edge(g)) => {
            edge_runs_on(result, e, operand, g, on).is_some()
                || edge_runs_on(operand, g, result, e, on).is_some()
        }
        _ => false,
    }
}

/// Whether the surfaces of two faces, together at `point`, are still
/// together a `step` away from it, one way or the other: two that only
/// touch there (a ball resting on a wall) part by the square of the step.
fn one_surface(
    (a, f): (&BRep, FaceHandle),
    (b, g): (&BRep, FaceHandle),
    point: &Point3,
    step: f64,
    on: f64,
) -> bool {
    use popkern_core::geometry::surface::SurfaceEval;
    use popkern_core::geometry::uv_projection::project_point_to_uv;
    let surface = |body: &BRep, face| {
        let surface = body.faces.get(face)?.surface.as_ref()?;
        Some(surface.geometry.clone())
    };
    let (Some(first), Some(second)) = (surface(a, f), surface(b, g)) else {
        return false;
    };
    let Some((u, v)) = project_point_to_uv(&first, point) else {
        return false;
    };
    let ways = [first.partial_u(u, v), first.partial_v(u, v)];
    let ways = ways.iter().filter_map(Vec3::normalized);
    // Along each way of the chart, to one side or the other: a surface
    // may end within the step.
    ways.into_iter().all(|way| {
        [step, -step].iter().any(|&s| {
            let q = project_point_to_uv(&first, &(*point + way * s));
            let q = q.map(|(u, v)| first.point_at(u, v));
            q.is_some_and(|q| {
                project_point_to_uv(&second, &q)
                    .is_some_and(|(u, v)| second.point_at(u, v).distance_to(&q) <= on)
            })
        })
    })
}

/// Whether an inner point of `face` lies on `on_face`.
fn face_runs_on(
    body: &BRep,
    face: FaceHandle,
    other: &BRep,
    on_face: FaceHandle,
    on: f64,
) -> Option<()> {
    use popkern_core::geometry::surface::SurfaceEval;
    let surface = body.faces.get(face)?.surface.as_ref()?;
    let there = |q: &Point3| {
        popkern_core::geometry::uv_projection::project_point_to_uv(&surface.geometry, q)
            .and_then(|(u, v)| surface.geometry.normal_at(u, v).normalized())
            .is_some_and(|n| lies_on(other, on_face, q, &n, on))
    };
    // A face across its chart's seam has no point between its chart
    // bounds: points beside its boundary answer for it.
    let inner = interior_point_where(body, face, there).is_some()
        || crate::operation::contact::point_inside_boundary(body, face, &there).is_some();
    inner.then_some(())
}

/// Whether a point inside `edge`'s span lies along `on_edge`.
fn edge_runs_on(
    body: &BRep,
    edge: EdgeHandle,
    other: &BRep,
    on_edge: EdgeHandle,
    on: f64,
) -> Option<()> {
    let c = body.edges.get(edge)?.curve.as_ref()?;
    let runs = (1..16).any(|i| {
        let t = c.t_start + (c.t_end - c.t_start) * f64::from(i) / 16.0;
        let way = c.geometry.tangent_at(t).normalized();
        way.is_some_and(|way| along(other, on_edge, &c.geometry.point_at(t), &way, on))
    });
    runs.then_some(())
}

/// Whether `edge` of `body` runs through `point` along `way`.
fn along(body: &BRep, edge: EdgeHandle, point: &Point3, way: &Vec3, on: f64) -> bool {
    let read = || -> Option<bool> {
        let c = body.edges.get(edge)?.curve.as_ref()?;
        let s = foot(&c.geometry, point)?;
        let near = c.geometry.point_at(s).distance_to(point) <= on
            && within(&c.geometry, s, (c.t_start, c.t_end));
        Some(near && parallel(&c.geometry.tangent_at(s).normalized()?, way))
    };
    read() == Some(true)
}

/// Whether parameter `t` of `curve` falls in `span`, a round curve's read
/// a period over where that is nearer (`foot` answers in one turn, an
/// arc's span may lie in the next).
fn within(curve: &CurveGeometry, t: f64, span: (f64, f64)) -> bool {
    let round = match curve {
        CurveGeometry::Circle { .. }
        | CurveGeometry::Arc { .. }
        | CurveGeometry::Ellipse { .. } => true,
        CurveGeometry::Line { .. }
        | CurveGeometry::Parabola { .. }
        | CurveGeometry::Hyperbola { .. }
        | CurveGeometry::Nurbs(_) => false,
    };
    let middle = 0.5 * (span.0 + span.1);
    let turns = if round {
        ((middle - t) / TAU).round()
    } else {
        0.0
    };
    in_range(curve, t + turns * TAU, span.0, span.1)
}

/// The operands' entities with padded bounds.
struct Boxes<'a> {
    operands: &'a [&'a BRep],
    faces: Vec<(usize, FaceHandle, Aabb)>,
    edges: Vec<(usize, EdgeHandle, Aabb)>,
}

impl<'a> Boxes<'a> {
    fn new(operands: &'a [&'a BRep], on: f64) -> Self {
        let (mut faces, mut edges) = (Vec::new(), Vec::new());
        for (k, body) in operands.iter().enumerate() {
            let boxed = crate::intersect::compute_face_aabbs(body);
            faces.extend(boxed.into_iter().map(|(f, b)| (k, f, padded(&b, on))));
            edges.extend(body.edges.iter().filter_map(|(e, edge)| {
                let c = edge.curve.as_ref()?;
                let range = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
                Some((k, e, padded(&c.geometry.curve_bounding_box(range), on)))
            }));
        }
        Self {
            operands,
            faces,
            edges,
        }
    }

    /// The operand faces `face` lies on at its inner `point`, and, where
    /// it lies on several, at a second one too: a touch and a coincidence
    /// look alike at one.
    fn faces_holding(
        &self,
        result: &BRep,
        face: FaceHandle,
        (point, normal): (&Point3, &Vec3),
        on: f64,
    ) -> Vec<(usize, EntityHandle)> {
        let holds =
            |k: usize, f: FaceHandle, p: &Point3, n: &Vec3| lies_on(self.operands[k], f, p, n, on);
        let mut lies: Vec<(usize, FaceHandle)> = self
            .faces
            .iter()
            .filter(|(k, f, b)| contains(b, point) && holds(*k, *f, point, normal))
            .filter(|(k, f, b)| {
                let step = 0.1 * (b.max - b.min).length();
                one_surface((result, face), (self.operands[*k], *f), point, step, on)
            })
            .map(|(k, f, _)| (*k, *f))
            .collect();
        if lies.len() > 1 {
            let reach = result
                .face_outer_loop_sample_positions(face, 4)
                .iter()
                .map(|p| p.distance_to(point))
                .fold(0.0, f64::max);
            let away = |q: &Point3| 10.0 * q.distance_to(point) > reach;
            if let Some((q, n)) = interior_point_where(result, face, away) {
                lies.retain(|&(k, f)| holds(k, f, &q, &n));
            }
        }
        lies.into_iter().map(|(k, f)| (k, f.into())).collect()
    }

    /// The middle of `edge` and the operand edges it lies along there.
    fn edges_holding(
        &self,
        result: &BRep,
        edge: EdgeHandle,
        on: f64,
    ) -> Option<(Point3, Vec<(usize, EntityHandle)>)> {
        let curve = result.edges.get(edge)?.curve.as_ref()?;
        let t = 0.5 * (curve.t_start + curve.t_end);
        let point = curve.geometry.point_at(t);
        let tangent = curve.geometry.tangent_at(t).normalized()?;
        let lies = self
            .edges
            .iter()
            .filter(|(k, e, b)| {
                contains(b, &point) && along(self.operands[*k], *e, &point, &tangent, on)
            })
            .map(|(k, e, _)| (*k, (*e).into()))
            .collect();
        Some((point, lies))
    }

    /// The operand vertices standing at `p`.
    fn vertices_at(&self, p: &Point3, on: f64) -> Vec<(usize, EntityHandle)> {
        let at = |(k, body): (usize, &&BRep)| {
            body.vertices
                .iter()
                .filter(|(_, v)| v.position.distance_to(p) <= on)
                .map(|(v, _): (VertexHandle, _)| (k, v.into()))
                .collect::<Vec<_>>()
        };
        self.operands.iter().enumerate().flat_map(at).collect()
    }
}

#[cfg(test)]
#[path = "history_check_tests.rs"]
mod tests;
