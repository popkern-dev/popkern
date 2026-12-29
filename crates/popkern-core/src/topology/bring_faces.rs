//! Give faces other surfaces a small way off, their boundary brought along.
//!
//! A face that takes a neighbouring body's surface must end on it: each of
//! its vertices goes to where that surface meets the surfaces of the faces
//! beside it, each of its edges with them, so the walls round the face are
//! lengthened or shortened by the gap and stay where they were. Where a
//! wall runs nearly along the new surface the two meet far off or nowhere:
//! the vertex then goes straight to the surface and what it leaves open is
//! stamped on the edges and vertices, as any inconsistency is
//! ([`super::tolerance_policy`]).

use std::collections::{BTreeMap, BTreeSet};

use crate::error::CoreError;
use crate::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge};
use crate::geometry::fitting::interpolate_curve;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry, SurfaceOnFace};
use crate::geometry::transform::Transform3;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::brep::brep_transforms::{transform_curve_on_edge, transform_surface};
use crate::topology::tolerance_policy::{PastCeiling, Touched};
use crate::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

/// Rounds of putting a point on each surface in turn.
const ROUNDS: usize = 64;
/// How many times the way to the new surface a point may go to stay on the
/// surfaces beside it too.
const ASIDE: f64 = 4.0;
/// Steps along a curve to the point of it nearest a place beside it.
const NEWTON_STEPS: usize = 8;
/// Spans a bent edge is fitted over, doubled until it holds.
const SPANS: [usize; 4] = [16, 32, 64, 128];

/// What bringing faces onto other surfaces did.
#[derive(Debug, Clone, Default)]
pub struct Brought {
    /// The faces' edges, which moved with them.
    pub edges: Vec<EdgeHandle>,
    /// The farthest any vertex went.
    pub farthest: f64,
}

/// The surfaces a point is to lie on.
struct Places<'a> {
    /// The new ones: these it must.
    new: Vec<&'a SurfaceGeometry>,
    /// The ones beside.
    beside: Vec<&'a SurfaceGeometry>,
}

impl Places<'_> {
    fn off(p: &Point3, surface: &SurfaceGeometry) -> Option<(Point3, f64)> {
        let (u, v) = surface.closest_point(p)?;
        let foot = surface.point_at(u, v);
        Some((foot, foot.distance_to(p)))
    }

    /// `p` put on `surfaces` in turn until it lies on all of them.
    fn meet(mut p: Point3, surfaces: &[&SurfaceGeometry], within: f64) -> Option<Point3> {
        for _ in 0..ROUNDS {
            let mut widest: f64 = 0.0;
            for surface in surfaces {
                let (foot, off) = Self::off(&p, surface)?;
                widest = widest.max(off);
                p = foot;
            }
            if widest <= within {
                return Some(p);
            }
        }
        None
    }

    /// Where `p` goes.
    fn settle(&self, p: Point3, within: f64) -> Option<Point3> {
        let straight = Self::meet(p, &self.new, within)?;
        let way = straight.distance_to(&p);
        let all: Vec<&SurfaceGeometry> = self.beside.iter().chain(&self.new).copied().collect();
        let on_all =
            Self::meet(p, &all, within).filter(|q| q.distance_to(&p) <= ASIDE * way.max(within));
        Some(on_all.unwrap_or(straight))
    }
}

impl BRep {
    /// `face`'s surface moved by `by`, to bring the face onto
    /// ([`Self::bring_faces_onto`]); `None` for a face without one.
    pub fn face_surface_moved(&self, face: FaceHandle, by: Vec3) -> Option<SurfaceOnFace> {
        let own = self.faces.get(face)?.surface.as_ref()?;
        let t = Transform3::translation(by.x, by.y, by.z);
        Some(SurfaceOnFace {
            geometry: transform_surface(&own.geometry, &t, 1.0),
            orientation: own.orientation,
        })
    }

    /// Give each face its surface in `onto`, its boundary brought onto it.
    /// On an error the body is left part way: work on a copy.
    ///
    /// # Errors
    ///
    /// A boundary point the new surface has no foot for, a bent edge no fit
    /// holds, a pcurve that will not project.
    pub fn bring_faces_onto(
        &mut self,
        onto: &[(FaceHandle, SurfaceOnFace)],
    ) -> Result<Brought, CoreError> {
        let mark = self.journal_mark();
        let moved: BTreeSet<FaceHandle> = onto.iter().map(|(f, _)| *f).collect();
        for (face, surface) in onto {
            self.set_face_surface(*face, Some(surface.clone()));
        }
        let within = 0.01 * Tolerance::default().linear();
        let round = self.faces_round_vertices(&moved);
        let mut goes: BTreeMap<VertexHandle, Point3> = BTreeMap::new();
        let mut farthest: f64 = 0.0;
        for (&v, faces) in &round.faces {
            let from = self.vertices[v].position;
            let to = self.places(faces, &moved).settle(from, within);
            let to = to.ok_or_else(|| no_foot("vertex"))?;
            farthest = farthest.max(to.distance_to(&from));
            goes.insert(v, to);
        }
        let mut brought = Vec::new();
        for (&e, faces) in &round.edges {
            let own = faces.iter().any(|f| moved.contains(f));
            if let Some(curve) = self.brought_edge(e, faces, (&moved, own), &goes, within)? {
                self.set_edge_curve(e, Some(curve));
            }
            if own {
                brought.push(e);
            }
        }
        for (&v, &to) in &goes {
            self.set_vertex_position(v, to);
        }
        let beside: BTreeSet<FaceHandle> = round.faces.values().flatten().copied().collect();
        let beside: Vec<FaceHandle> = beside.into_iter().collect();
        self.recompute_pcurves_for(&beside)?;
        let mut touched = Touched::since(self, &mark);
        touched.past_ceiling = PastCeiling::Admit;
        touched.growth_bound = Some(ASIDE * farthest);
        // A bent edge beside a face keeps its end: how far its vertex went is
        // the vertex's to hold, however far past the ceiling.
        touched.gap_allowance = Some(ASIDE * farthest);
        self.settle_tolerances(&touched);
        Ok(Brought {
            edges: brought,
            farthest,
        })
    }

    fn places<'a>(
        &'a self,
        faces: &BTreeSet<FaceHandle>,
        moved: &BTreeSet<FaceHandle>,
    ) -> Places<'a> {
        let surfaces = |new: bool| {
            faces
                .iter()
                .filter(|f| moved.contains(f) == new)
                .filter_map(|&f| self.faces.get(f)?.surface.as_ref().map(|s| &s.geometry))
                .collect()
        };
        Places {
            new: surfaces(true),
            beside: surfaces(false),
        }
    }

    /// Where edge `e` runs once its ends have gone where `goes` says; `None`
    /// to leave it.
    fn brought_edge(
        &self,
        e: EdgeHandle,
        faces: &BTreeSet<FaceHandle>,
        (moved, own): (&BTreeSet<FaceHandle>, bool),
        goes: &BTreeMap<VertexHandle, Point3>,
        within: f64,
    ) -> Result<Option<CurveOnEdge>, CoreError> {
        let Some(curve) = self.edges.get(e).and_then(|e| e.curve.as_ref()) else {
            return Ok(None);
        };
        let end = |t: f64| {
            let p = curve.geometry.point_at(t);
            let near = |v: &VertexHandle| self.vertices[*v].position.distance_to(&p);
            let (v0, v1) = self.edge_vertices(e)?;
            let v = if near(&v0) <= near(&v1) { v0 } else { v1 };
            Some(goes.get(&v).copied().unwrap_or(self.vertices[v].position))
        };
        let (Some(from), Some(to)) = (end(curve.t_start), end(curve.t_end)) else {
            return Ok(None);
        };
        let straight = match curve.geometry {
            CurveGeometry::Line { .. } => true,
            CurveGeometry::Circle { .. }
            | CurveGeometry::Arc { .. }
            | CurveGeometry::Ellipse { .. }
            | CurveGeometry::Parabola { .. }
            | CurveGeometry::Hyperbola { .. }
            | CurveGeometry::Nurbs(_) => false,
        };
        if !own {
            // A line lengthens; any other curve keeps its end, the way to the
            // vertex a gap the vertex holds.
            return Ok(straight
                .then(|| CurveOnEdge::line_segment(from, to, 0.0))
                .flatten());
        }
        let places = self.places(faces, moved);
        let n = SPANS[0];
        let at = |i: usize, n: usize| {
            curve.t_start + (curve.t_end - curve.t_start) * i as f64 / n as f64
        };
        let mut along = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let p = curve.geometry.point_at(at(i, n));
            let q = places.settle(p, within).ok_or_else(|| no_foot("edge"))?;
            along.push((p, q));
        }
        if let Some((by, scale)) = moved_and_scaled(&along, 2.0 * within) {
            let mut moved = curve.clone();
            transform_curve_on_edge(&mut moved, &by, scale);
            if run_to(&mut moved, [from, to]) {
                return Ok(Some(moved));
            }
        }
        if straight {
            return Ok(CurveOnEdge::line_segment(from, to, 0.0));
        }
        for n in SPANS {
            let mut points = Vec::with_capacity(n + 1);
            for i in 0..=n {
                let p = curve.geometry.point_at(at(i, n));
                points.push(places.settle(p, within).ok_or_else(|| no_foot("edge"))?);
            }
            points[0] = from;
            points[n] = to;
            let params: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
            let fit = CurveGeometry::Nurbs(interpolate_curve(&points, &params, 3)?);
            let holds = (0..n).all(|i| {
                let p = fit.point_at((i as f64 + 0.5) / n as f64);
                places
                    .new
                    .iter()
                    .all(|s| Places::off(&p, s).is_some_and(|(_, off)| off <= 10.0 * within))
            });
            if holds {
                return Ok(Some(CurveOnEdge {
                    geometry: fit,
                    t_start: 0.0,
                    t_end: 1.0,
                }));
            }
        }
        Err(CoreError::PreconditionFailed(format!(
            "no fit of edge {e:?} holds the surface it was brought onto"
        )))
    }

    /// The faces round each vertex of `faces`, and the edges that end there
    /// with the faces they bound.
    fn faces_round_vertices(&self, faces: &BTreeSet<FaceHandle>) -> Round {
        let mut round = Round::default();
        let face_of = |l| self.loops.get(l).map(|l| l.face);
        for h in self.half_edges.values() {
            if face_of(h.loop_).is_some_and(|f| faces.contains(&f)) {
                round.faces.entry(h.origin).or_default();
            }
        }
        let (mut at, mut bound) = (Vec::new(), Vec::new());
        for h in self.half_edges.values() {
            let Some(face) = face_of(h.loop_) else {
                continue;
            };
            let far = self.half_edges.get(h.next).map(|n| n.origin);
            let ends = [Some(h.origin), far];
            let ends = ends
                .iter()
                .flatten()
                .filter(|v| round.faces.contains_key(v));
            for &v in ends {
                at.push((v, face));
                bound.push((h.edge, face));
            }
        }
        for (v, face) in at {
            round.faces.entry(v).or_default().insert(face);
        }
        for (e, face) in bound {
            round.edges.entry(e).or_default().insert(face);
        }
        round
    }
}

/// Runs `curve`, moved and scaled whole, on to `ends`, which stand along it:
/// a rim grows round its axis while its corner slides along a channel's
/// straight side, and stops short of it by a share of the growth. Whether it
/// reaches both; a free-form curve has nothing past its ends to run on to.
fn run_to(curve: &mut CurveOnEdge, ends: [Point3; 2]) -> bool {
    let geometry = &curve.geometry;
    let runs_on = match geometry {
        CurveGeometry::Line { .. }
        | CurveGeometry::Circle { .. }
        | CurveGeometry::Arc { .. }
        | CurveGeometry::Ellipse { .. }
        | CurveGeometry::Parabola { .. }
        | CurveGeometry::Hyperbola { .. } => true,
        CurveGeometry::Nurbs(_) => false,
    };
    let reach = Tolerance::default().linear_reach();
    let reached = |mut t: f64, end: &Point3| {
        for _ in 0..NEWTON_STEPS {
            let way = *end - geometry.point_at(t);
            if way.length() <= reach {
                return Some(t);
            }
            if !runs_on {
                break;
            }
            let along = geometry.derivative_at(t, 1);
            t += way.dot(&along) / along.dot(&along).max(f64::MIN_POSITIVE);
        }
        None
    };
    let run = reached(curve.t_start, &ends[0]).zip(reached(curve.t_end, &ends[1]));
    if let Some((t0, t1)) = run {
        (curve.t_start, curve.t_end) = (t0, t1);
        match &mut curve.geometry {
            CurveGeometry::Arc {
                start_angle,
                end_angle,
                ..
            } => {
                *start_angle = start_angle.min(t0.min(t1));
                *end_angle = end_angle.max(t0.max(t1));
            }
            CurveGeometry::Line { .. }
            | CurveGeometry::Circle { .. }
            | CurveGeometry::Ellipse { .. }
            | CurveGeometry::Parabola { .. }
            | CurveGeometry::Hyperbola { .. }
            | CurveGeometry::Nurbs(_) => {}
        }
    }
    run.is_some()
}

/// The one move and change of size that takes the first of each pair to the
/// second within `within`, by least squares: with it a line, circle or
/// ellipse stays one.
fn moved_and_scaled(pairs: &[(Point3, Point3)], within: f64) -> Option<(Transform3, f64)> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let middle = |of: fn(&(Point3, Point3)) -> Point3| {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let sum = pairs.iter().fold(zero, |s, p| s + (of(p) - origin));
        sum * (1.0 / pairs.len() as f64)
    };
    let (p0, q0) = (middle(|p| p.0), middle(|p| p.1));
    let (with, own) = pairs.iter().fold((0.0, 0.0), |(with, own), (p, q)| {
        let arm: Vec3 = *p - origin - p0;
        (with + arm.dot(&(*q - origin - q0)), own + arm.dot(&arm))
    });
    let scale: f64 = with / own;
    if !(scale.is_finite() && scale > 0.0) {
        return None;
    }
    let by = q0 - p0 * scale;
    let moved =
        Transform3::translation(by.x, by.y, by.z).compose(&Transform3::scale_uniform(scale));
    pairs
        .iter()
        .all(|(p, q)| moved.apply_point(p).distance_to(q) <= within)
        .then_some((moved, scale))
}

#[derive(Default)]
struct Round {
    faces: BTreeMap<VertexHandle, BTreeSet<FaceHandle>>,
    edges: BTreeMap<EdgeHandle, BTreeSet<FaceHandle>>,
}

fn no_foot(of: &str) -> CoreError {
    CoreError::PreconditionFailed(format!(
        "a point of the face's {of} has no foot on its new surface"
    ))
}

#[cfg(test)]
#[path = "bring_faces_tests.rs"]
mod tests;
