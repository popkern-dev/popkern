//! Pieces of a chart's seam between two faces on one surface.
//!
//! A face on a closed chart that is cut by part of its seam is cut by all of
//! it that crosses the face: what reads the face lays its trims out over one
//! period, from one side of the cut to the other. Two faces of a ball that met
//! across a piece of the seam were joined there while the rest of it went on
//! cutting the joined face about the poles: laid out it covered more than a
//! turn, and the next boolean could not walk it (corpus FS-X3 6033).

use popkern_core::geometry::chart::{ChartDescriptor, ops::periodic_gap};
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle};

/// Two chart points along an edge, off its ends (one may be a pole).
type Along = [(f64, f64); 2];

fn along(brep: &BRep, edge: EdgeHandle, surface: &SurfaceGeometry) -> Option<Along> {
    let c = brep.edges.get(edge)?.curve.as_ref()?;
    let at = |s: f64| {
        let p = c.geometry.point_at(c.t_start + (c.t_end - c.t_start) * s);
        surface.closest_point(&p)
    };
    Some([at(0.25)?, at(0.75)?])
}

/// Whether `edge`, between the two `faces` of one chart, runs on the line of
/// a seam one of them keeps.
pub(super) fn carries_on_a_seam(
    brep: &BRep,
    edge: EdgeHandle,
    faces: [FaceHandle; 2],
    reach: f64,
) -> bool {
    let Some(surface) = brep.faces.get(faces[0]).and_then(|f| f.surface.as_ref()) else {
        return false;
    };
    let surface = &surface.geometry;
    let (pu, pv) = ChartDescriptor::periods_of(surface);
    if pu.is_none() && pv.is_none() {
        return false;
    }
    let Some(own) = along(brep, edge, surface) else {
        return false;
    };
    // Whether both of `a`'s points and `b`'s lie on one line of the chart
    // across a closed direction.
    let one_line = |a: &Along, b: &Along| {
        let within = |x: f64, y: f64, period: Option<f64>, speed: f64| {
            period.is_some_and(|p| periodic_gap(x, y, p) * speed <= reach)
        };
        let from = a[0];
        let points = || [&a[1], &b[0], &b[1]].into_iter();
        let u = points().all(|&(u, v)| within(from.0, u, pu, surface.partial_u(u, v).length()));
        let v = points().all(|&(u, v)| within(from.1, v, pv, surface.partial_v(u, v).length()));
        u || v
    };
    let face_of = |h| Some(brep.loops.get(brep.half_edges.get(h)?.loop_)?.face);
    let seams = brep.edges.iter().filter(|(_, e)| {
        let sides = face_of(e.half_edge).zip(
            brep.half_edges
                .get(e.half_edge)
                .and_then(|h| h.mate())
                .and_then(face_of),
        );
        sides.is_some_and(|(a, b)| a == b && faces.contains(&a))
    });
    seams
        .filter_map(|(e, _)| along(brep, e, surface))
        .any(|seam| one_line(&own, &seam))
}

#[cfg(test)]
#[path = "seam_piece_tests.rs"]
mod tests;
