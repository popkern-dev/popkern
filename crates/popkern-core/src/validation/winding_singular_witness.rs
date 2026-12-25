//! The winding of a loop that touches a singular row of its chart (a
//! ball's pole, a cone's apex).
//!
//! Such a loop is no polygon of the chart as sampled: its samples on the
//! row carry any coordinate along it. The polygon is closed there by the
//! row itself, from the meridian the loop arrives on to the one it leaves
//! on, and which way round is the interior-left rule's own statement: with
//! the flag `true` the face lies left of its loops, so the row is walked
//! with the chart above it on the left, with `false` the other way. Each
//! flag is therefore tried whole: the row walked its way, the polygon must
//! close and its area have the flag's sign. The flag one polygon alone
//! agrees with is the honest one; where both close (a lune from pole to
//! pole, a whole ball: the loop bounds a region either way) or neither
//! does, the loop decides nothing.
//!
//! A chart with two singular rows needs a seam in the loop as well: a face
//! may hold the other pole inside it only behind a slit, and a loop with
//! none may bound the region holding it.
//!
//! This replaces a reading at the boundary point farthest from the pole,
//! which took the face to lie between the two. A ball's piece running past
//! that point (its boundary turning back round a rod's rim) was turned
//! inside out and could not be meshed (generated corpus CP-V 18485, X
//! 4629, FB-V 11363, PK-1428), as a sphere's had been (SS-X3 12301,
//! PK-1397).

use crate::geometry::chart::atlas::along_offset;
use crate::geometry::chart::ops::{nearest_offset, singular_point_near};
use crate::geometry::chart::{Axis, ChartDescriptor, SingularRow};
use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle};

/// How near its end on a singular row an edge's course is read, as a part
/// of its span: the audit's samples are an eighth of it apart, and a curve
/// may turn on its way in.
const APPROACH: f64 = 1.0e-3;

/// A loop's stop in the chart, the singular row's coordinate second.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Stop {
    /// A regular point.
    At(f64, f64),
    /// On the singular row at this coordinate; whether the loop leaves it
    /// along the edge it came by (a seam's two sides).
    Row { at: f64, back: bool },
}

impl BRep {
    /// `Some(honest)` for a face whose outer loop touches singular rows of
    /// one axis, read from its loop's winding (module docs), else `None`.
    pub(super) fn singular_side_witness(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        orientation: bool,
    ) -> Option<bool> {
        let start = self.loops.get(self.faces.get(face)?.outer_loop)?.half_edge;
        let members = self.loop_half_edges(start)?;
        let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
        let mut samples = Vec::new();
        for &he in &members {
            samples.extend(self.fin_course(he, surface, &descriptor)?);
        }
        let axis = samples.iter().find_map(|s| s.row)?.axis;
        if samples
            .iter()
            .any(|s| s.row.is_some_and(|r| r.axis != axis))
        {
            return None;
        }
        let rows = descriptor.singular_rows.iter();
        if rows.filter(|r| r.axis == axis).count() > 1
            && !members.iter().any(|&he| self.is_seam_use(he, face))
        {
            return None;
        }
        // Read with the row along the first coordinate; the axes swapped
        // turn the chart over.
        let (along, across, turned) = match axis {
            Axis::V => (Axis::U, Axis::V, false),
            Axis::U => (Axis::V, Axis::U, true),
        };
        let period = |a: Axis| descriptor.period(a).map(|p| p.period);
        let stops = stops(&samples, axis);
        let periods = (period(along), period(across));
        let winds = |flag: bool| closes_as(&stops, periods, flag != turned);
        match (winds(true), winds(false)) {
            (true, false) => Some(orientation),
            (false, true) => Some(!orientation),
            _ => None,
        }
    }

    /// The course of the fin `he` in its face's chart, its own way.
    fn fin_course(
        &self,
        he: HalfEdgeHandle,
        surface: &SurfaceGeometry,
        descriptor: &ChartDescriptor,
    ) -> Option<Vec<Sample>> {
        let edge = self.half_edges.get(he)?.edge;
        let mut course: Vec<Sample> = self
            .half_edge_uv_samples(he, surface)
            .ok()?
            .into_iter()
            .map(|uv| Sample {
                uv,
                edge,
                row: singular_point_near(
                    descriptor,
                    &surface.point_at(uv.0, uv.1),
                    Tolerance::default().linear(),
                )
                .map(|(row, _)| row),
            })
            .collect();
        // Beside an end on a row, the edge's own curve says where it goes.
        let curve = self.edges.get(edge).and_then(|e| e.curve.as_ref());
        let forward = self.fin_along_curve(he).and_then(|a| a.known());
        if let (Some(c), Some(forward)) = (curve, forward) {
            let beside = |fraction: f64| {
                let f = if forward { fraction } else { 1.0 - fraction };
                let p = c.geometry.point_at(c.t_start + (c.t_end - c.t_start) * f);
                let near = singular_point_near(descriptor, &p, Tolerance::default().linear());
                let uv = surface.closest_point(&p)?;
                near.is_none().then_some(Sample {
                    uv,
                    edge,
                    row: None,
                })
            };
            if course.last().is_some_and(|s| s.row.is_some())
                && let Some(s) = beside(1.0 - APPROACH)
            {
                course.insert(course.len() - 1, s);
            }
            if course.first().is_some_and(|s| s.row.is_some())
                && let Some(s) = beside(APPROACH)
            {
                course.insert(1, s);
            }
        }
        Some(course)
    }

    /// The half-edges of the loop starting at `start`, in order.
    fn loop_half_edges(&self, start: HalfEdgeHandle) -> Option<Vec<HalfEdgeHandle>> {
        let mut out = vec![start];
        let mut cur = self.half_edges.get(start)?.next;
        while cur != start {
            out.push(cur);
            cur = self.half_edges.get(cur)?.next;
            if out.len() > self.half_edges.len() {
                return None;
            }
        }
        Some(out)
    }

    /// Whether `face` lies on both sides of the edge `he` uses: a seam.
    fn is_seam_use(&self, he: HalfEdgeHandle, face: FaceHandle) -> bool {
        self.half_edges
            .get(he)
            .and_then(|h| self.half_edges.get(h.mate()?))
            .and_then(|m| self.loops.get(m.loop_))
            .is_some_and(|l| l.face == face)
    }
}

/// A sample of a loop: its chart point, the edge it is on and the
/// singular row it lies on, if any.
struct Sample {
    uv: (f64, f64),
    edge: EdgeHandle,
    row: Option<SingularRow>,
}

/// The loop's stops from a regular one on, each visit to a row once.
fn stops(samples: &[Sample], axis: Axis) -> Vec<Stop> {
    let n = samples.len();
    let Some(first) = samples.iter().position(|s| s.row.is_none()) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut came_by = samples[first].edge;
    for k in first..first + n {
        let s = &samples[k % n];
        match s.row {
            None => {
                came_by = s.edge;
                out.push(match axis {
                    Axis::V => Stop::At(s.uv.0, s.uv.1),
                    Axis::U => Stop::At(s.uv.1, s.uv.0),
                });
            }
            Some(row) => {
                if matches!(out.last(), Some(Stop::Row { .. })) {
                    continue;
                }
                let leaves = (k + 1..k + n).map(|j| &samples[j % n]);
                let leaves_by = leaves.into_iter().find(|s| s.row.is_none());
                out.push(Stop::Row {
                    at: row.at,
                    back: leaves_by.is_some_and(|s| s.edge == came_by),
                });
            }
        }
    }
    out
}

/// Whether the loop through `stops` closes on a polygon wound as `left`
/// (counter-clockwise, its face on the left) says, each singular row
/// walked with the face on that side.
fn closes_as(stops: &[Stop], (along, across): (Option<f64>, Option<f64>), left: bool) -> bool {
    let Some(&Stop::At(x0, y0)) = stops.first() else {
        return false;
    };
    let nearest = |to: f64, from: f64, period: Option<f64>| {
        period.map_or(to, |p| from + nearest_offset(to, from, p))
    };
    let mut polygon = vec![(x0, y0)];
    let mut row: Option<(f64, bool)> = None;
    for stop in stops.iter().skip(1).chain(stops.first()) {
        let Some(&(x, y)) = polygon.last() else {
            return false;
        };
        let (to, height) = match *stop {
            Stop::Row { at, back } => {
                row = Some((at, back));
                continue;
            }
            Stop::At(to, height) => (to, height),
        };
        let height = nearest(height, y, across);
        let Some((at, back)) = row.take() else {
            polygon.push((nearest(to, x, along), height));
            continue;
        };
        // The chart above the row lies left of a walk to larger values.
        let way = if (y > at) == left { 1.0 } else { -1.0 };
        let run = match along {
            Some(p) if back => way * p,
            _ => way * along_offset(along, x, to, way),
        };
        if run * way <= 0.0 {
            return false;
        }
        polygon.extend([(x, at), (x + run, at), (x + run, height)]);
    }
    let (Some(&first), Some(&last)) = (polygon.first(), polygon.last()) else {
        return false;
    };
    let gap = |a: f64, b: f64, p: Option<f64>| p.is_some_and(|p| (a - b).abs() > 0.25 * p);
    if gap(first.0, last.0, along) || gap(first.1, last.1, across) {
        return false;
    }
    let (mut twice_area, mut perimeter) = (0.0, 0.0);
    for (a, b) in polygon.iter().zip(polygon.iter().cycle().skip(1)) {
        twice_area += (a.0 - x0) * (b.1 - y0) - (b.0 - x0) * (a.1 - y0);
        perimeter += (b.0 - a.0).abs() + (b.1 - a.1).abs();
    }
    twice_area.abs() > 1.0e-9 * perimeter * perimeter && (twice_area > 0.0) == left
}

#[cfg(test)]
#[path = "winding_singular_witness_tests.rs"]
mod tests;
