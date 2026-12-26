//! The seam of a face bounded by rings alone.
//!
//! A STEP writer may bound a cylinder's wall by its two rims and nothing
//! joining them, or a dome by its one rim. The kernel's own closed faces
//! carry a seam (`BRep::cylinder`: a ruling used twice), and what walks a
//! face's loops reads it: 161 of the 196 halvings of imported parts with
//! such a face were declined, against 13 of 436 without (PK-1468). This
//! operator gives the face its seam:
//!
//! - two rings round the chart (a band): an edge between them along the
//!   surface, the rings one loop (E + 1, L − 1);
//! - one ring round a pole (a dome, a cone's tip): an edge from it to a
//!   vertex at the pole (V + 1, E + 1). A vertex loop there is replaced.
//!
//! The seam runs where a ring has a vertex if it can, clear of the face's
//! holes; a ring with no vertex there is split (V + 1, E + 1). Which pole
//! a dome holds, and which way round a torus a band goes, its rings'
//! direction and orientation flag say: a flagged face lies left of its
//! loop. The surface, flag, name and shell do not change, nor does a hole
//! but for whole periods of its chart.
//!
//! It declines, the body unchanged, where the surface is no cylinder,
//! cone, sphere or ring torus, an edge is used twice (a seam already), the
//! loops wind otherwise, or no place is clear of the holes.

use crate::error::CoreError;
use crate::geometry::analytic_curves::circle_basis;
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::geometry::pcurve::Pcurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, VertexHandle};
use popkern_math::PortableMath;
use std::f64::consts::{FRAC_PI_2, PI};

#[path = "seam_ring_place.rs"]
mod place;
use place::{Chart, Ring};

/// Where the seam ends: on another ring, or at a singular row's point.
enum FarEnd {
    Ring(HalfEdgeHandle),
    Point(Point3),
}

impl BRep {
    /// Give a face bounded by rings alone its seam (see the module docs).
    /// Returns the seam.
    ///
    /// # Errors
    ///
    /// [`CoreError::PreconditionFailed`] naming why the face is left as it
    /// is; [`CoreError::InvalidHandle`] for an unknown face.
    pub fn seam_ring_face(
        &mut self,
        face: FaceHandle,
        tolerance: &Tolerance,
    ) -> Result<EdgeHandle, CoreError> {
        let mut work = self.clone();
        let edge = work.add_ring_seam(face, tolerance)?;
        *self = work;
        Ok(edge)
    }

    /// Whether `face` is bounded by one or two rings round its chart and
    /// has no seam.
    pub fn is_ring_face(&self, face: FaceHandle) -> bool {
        self.face_rings(face).is_ok()
    }

    /// The face's chart, its rings and its holes.
    fn face_rings(&self, face: FaceHandle) -> Result<(Chart, Vec<Ring>, Vec<Ring>), CoreError> {
        let decline = |why: &str| CoreError::PreconditionFailed(format!("{face:?} {why}"));
        let data = self
            .faces
            .get(face)
            .ok_or_else(|| CoreError::InvalidHandle(format!("unknown {face:?}")))?;
        let surface = data
            .surface
            .as_ref()
            .ok_or_else(|| decline("has no surface"))?;
        match &surface.geometry {
            SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Sphere { .. } => {}
            SurfaceGeometry::Torus {
                major_radius,
                minor_radius,
                ..
            } if minor_radius < major_radius => {}
            SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Nurbs(_)
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_) => {
                return Err(decline("is on no surface closed by an exact seam"));
            }
        }
        let (mut wound, mut holes) = (Vec::new(), Vec::new());
        let mut round_v = None;
        let loops = std::iter::once(data.outer_loop).chain(data.inner_loops.iter().copied());
        for loop_ in loops {
            if self.loops.get(loop_).is_none_or(|l| l.vertex.is_some()) {
                continue;
            }
            let turns = self
                .loop_period_winding(loop_, &surface.geometry)
                .ok_or_else(|| decline("has a loop whose winding does not read"))?;
            let (turn, in_v) = match turns {
                (0, 0) => {
                    holes.push(loop_);
                    continue;
                }
                (t @ (1 | -1), 0) => (t, false),
                (0, t @ (1 | -1)) => (t, true),
                _ => return Err(decline("has a loop winding its chart more than once")),
            };
            if *round_v.get_or_insert(in_v) != in_v {
                return Err(decline("has rings round both ways of its chart"));
            }
            wound.push((loop_, turn));
        }
        let paired = matches!(
            wound.as_slice(),
            [_] | [(_, 1), (_, -1)] | [(_, -1), (_, 1)]
        );
        let Some(round_v) = round_v.filter(|_| paired) else {
            return Err(decline("is not bounded by one ring or two opposite ones"));
        };
        let chart = Chart::of(surface, round_v, &Tolerance::default())
            .ok_or_else(|| decline("is on a chart open round its rings"))?;
        let read = |loop_: LoopHandle, turn: i64| {
            Ring::read(self, &chart, loop_, turn)
                .ok_or_else(|| decline("has a loop that does not read in its chart"))
        };
        let rings: Vec<Ring> = wound
            .iter()
            .map(|&(l, turn)| read(l, turn))
            .collect::<Result<_, _>>()?;
        let holes: Vec<Ring> = holes
            .into_iter()
            .map(|l| read(l, 0))
            .collect::<Result<_, _>>()?;
        let all = rings.iter().chain(&holes).flat_map(|r| &r.fins);
        let mut edges: Vec<EdgeHandle> = all.map(|&he| self.half_edges[he].edge).collect();
        let uses = edges.len();
        edges.sort_unstable();
        edges.dedup();
        if edges.len() != uses {
            return Err(decline("has an edge used twice already"));
        }
        Ok((chart, rings, holes))
    }

    fn add_ring_seam(
        &mut self,
        face: FaceHandle,
        tolerance: &Tolerance,
    ) -> Result<EdgeHandle, CoreError> {
        let decline = |why: &str| CoreError::PreconditionFailed(format!("{face:?} {why}"));
        let (chart, rings, holes) = self.face_rings(face)?;
        let along = place::seam_place(self, &chart, &rings, &holes, tolerance)
            .ok_or_else(|| decline("has no place for a seam clear of its holes"))?;
        // Each ring's fin that starts on the seam, the ring split there if
        // it has none.
        let mut starts = Vec::new();
        for ring in &rings {
            starts.push(
                self.ring_start_at(&chart, ring, along, tolerance)?
                    .ok_or_else(|| decline("has a ring that misses its seam"))?,
            );
        }
        let near = self
            .fin_start(&chart, starts[0])
            .ok_or_else(|| decline("lost a trim at its seam"))?;
        let side = chart.side_of(rings[0].turn);
        let (far, far_across) = match starts.get(1) {
            Some(&fin) => {
                let other = self
                    .fin_start(&chart, fin)
                    .ok_or_else(|| decline("lost a trim at its seam"))?;
                (
                    FarEnd::Ring(fin),
                    near.1 + chart.across(near.1, other.1, side),
                )
            }
            None => {
                let across = chart
                    .row_on(side)
                    .ok_or_else(|| decline("is one ring round nothing"))?;
                (FarEnd::Point(chart.point(along, across)), across)
            }
        };
        let (edge, out, back) = match far {
            FarEnd::Ring(fin) => {
                // The operator joins an inner loop to the outer one.
                let inner = &self.faces[face].inner_loops;
                let first_is_outer = !inner.contains(&self.half_edges[starts[0]].loop_);
                if first_is_outer {
                    let made = self.mekr(starts[0], fin)?;
                    (made.edge, made.half_edge, made.half_edge_twin)
                } else {
                    let made = self.mekr(fin, starts[0])?;
                    (made.edge, made.half_edge_twin, made.half_edge)
                }
            }
            FarEnd::Point(at) => {
                self.drop_vertex_loop_at(face, &at, tolerance)?;
                let made = self.mev(starts[0], at)?;
                (made.edge, made.half_edge, made.half_edge_twin)
            }
        };
        let ends = (self.half_edges[out].origin, self.half_edges[back].origin);
        let forward = self.edges[edge].half_edge == out;
        let curve = self
            .seam_curve(
                &chart,
                (along, near.1, far_across),
                ends,
                forward,
                tolerance,
            )
            .ok_or_else(|| decline("has rings that meet at its seam"))?;
        self.set_edge_curve(edge, Some(curve));
        // The loop chained round its chart: the first ring as it lies, the
        // seam at its end, the second ring from there, the seam back.
        let period = chart.period;
        let end = near.0 + rings[0].turn as f64 * period;
        let side_at = |x: f64, from: f64, to: f64| {
            Some(Pcurve::linear(chart.uv(x, from), chart.uv(x, to), 0.0, 1.0))
        };
        self.chain_fins(&chart, starts[0], out, near);
        self.set_fin_pcurve(out, side_at(end, near.1, far_across));
        let closed = self.chain_fins(&chart, self.half_edges[out].next, back, (end, far_across));
        if rings.len() == 2 && closed.is_none_or(|(x, _)| 4.0 * (x - near.0).abs() > period) {
            return Err(decline("has rings that do not close round its chart"));
        }
        self.set_fin_pcurve(back, side_at(near.0, far_across, near.1));
        let band = ((near.0, end), (near.1, far_across));
        for hole in &holes {
            self.hole_into_band(&chart, hole, band);
        }
        Ok(edge)
    }

    /// Kill the face's vertex loop standing at `at`, a pole its seam runs
    /// to: the seam's end takes its place.
    fn drop_vertex_loop_at(
        &mut self,
        face: FaceHandle,
        at: &Point3,
        tolerance: &Tolerance,
    ) -> Result<(), CoreError> {
        for l in self.face_vertex_loops(face) {
            let held = self.loops[l].vertex.and_then(|v| self.vertices.get(v));
            if held.is_some_and(|v| tolerance.within_linear(v.position.distance_to(at))) {
                self.kill_vertex_loop(l)?;
            }
        }
        Ok(())
    }

    /// The seam's curve between its vertices, run `forward` (out from the
    /// first ring) or back: a ruling, or the circle the chart line is.
    fn seam_curve(
        &self,
        chart: &Chart,
        (along, from, to): (f64, f64, f64),
        (a, b): (VertexHandle, VertexHandle),
        forward: bool,
        tolerance: &Tolerance,
    ) -> Option<CurveOnEdge> {
        let (p, q) = (
            self.vertices.get(a)?.position,
            self.vertices.get(b)?.position,
        );
        let ((p, q), (from, to)) = if forward {
            ((p, q), (from, to))
        } else {
            ((q, p), (to, from))
        };
        if ruled(&chart.surface) {
            return CurveOnEdge::line_segment(p, q, tolerance.linear());
        }
        let turn = to - from;
        let quarter = chart.point(along, from + FRAC_PI_2.copysign(turn));
        let across = chart.point(along, from + PI);
        let center = p + (across - p) * 0.5;
        let arm = p - center;
        let normal = arm.cross(&(quarter - center)).normalized()?;
        let (bu, bv): (Vec3, Vec3) = circle_basis(normal);
        let start = arm.dot(&bv).patan2(arm.dot(&bu));
        Some(CurveOnEdge {
            geometry: CurveGeometry::Circle {
                center,
                normal,
                radius: arm.length(),
            },
            t_start: start,
            t_end: start + turn.abs(),
        })
    }
}

/// Whether the chart lines across the rings are straight.
fn ruled(surface: &SurfaceGeometry) -> bool {
    match surface {
        SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Cone { .. }
        | SurfaceGeometry::Plane { .. } => true,
        SurfaceGeometry::Sphere { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => false,
    }
}

#[cfg(test)]
#[path = "seam_ring_face_tests.rs"]
mod tests;
