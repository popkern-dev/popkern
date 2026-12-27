//! Edges of a result that bound nothing, counted and left in sight.
//!
//! The assembler once left them behind: an edge run out and back inside one
//! face, and a loop shrunk to a point. Three repairs took them out by hand.
//! Now that every edge has its two sides given out once
//! (`cellular/edge_sides.rs`) none was found over the generated scenes, so
//! the repairs are gone; one that turns up again is recorded here, and is a
//! fault of whatever made it.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, Edge, EdgeHandle};

use super::chart_outline::bounds_whole_chart;
use crate::serve_region::ServeRegion;

/// Record the edges of `body`, on the faces `region` admits, that bound
/// nothing.
pub(crate) fn record_leftovers(body: &BRep, tolerance: &Tolerance, region: &ServeRegion) {
    let touched = |e: &EdgeHandle| region.admits_edge(body, *e);
    let count = |bounds_nothing: &dyn Fn(&Edge) -> bool| {
        let edges = body.edges.iter().filter(|(e, _)| touched(e));
        edges.filter(|(_, d)| bounds_nothing(d)).count()
    };
    let slits = count(&|d| is_slit(body, d, tolerance.linear_reach()));
    let points = count(&|d| is_point(body, d, tolerance.linear()));
    crate::complex_shadow::result_repaired("slit_left", slits);
    crate::complex_shadow::result_repaired("point_loop_left", points);
}

/// Whether both sides of `edge` lie on one face, in one place of its chart.
/// An outline of a whole closed surface is made of its seams.
fn is_slit(body: &BRep, edge: &Edge, reach: f64) -> bool {
    let side = |h| {
        let d = body.half_edges.get(h)?;
        Some((d.loop_, d.pcurve.as_ref()?, d.mate()?))
    };
    let Some((ring, there, mate)) = side(edge.half_edge) else {
        return false;
    };
    let Some((back_ring, back, _)) = side(mate).filter(|_| mate != edge.half_edge) else {
        return false;
    };
    let face_of = |l| body.loops.get(l).map(|l| l.face);
    let Some(face) = face_of(ring).filter(|&f| face_of(back_ring) == Some(f)) else {
        return false;
    };
    let Some(surface) = body.faces.get(face).and_then(|f| f.surface.as_ref()) else {
        return false;
    };
    let middle = |c: &popkern_core::geometry::pcurve::Pcurve| {
        let (t0, t1) = c.parameter_range();
        c.point_at(0.5 * (t0 + t1))
    };
    // A seam's sides stand a turn apart, and half way between them is the
    // far side of the surface.
    let (p, q) = (middle(there), middle(back));
    let on = |u: f64, v: f64| surface.geometry.point_at(u, v);
    let between = on(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
    between.distance_to(&on(p.x, p.y)) <= reach && !bounds_whole_chart(body, face, ring)
}

/// Whether `edge` starts and ends at one vertex and its curve never leaves
/// the point.
fn is_point(body: &BRep, edge: &Edge, linear: f64) -> bool {
    let Some(half) = body.half_edges.get(edge.half_edge) else {
        return false;
    };
    let across = half.mate().and_then(|m| body.half_edges.get(m));
    if across.is_none_or(|m| m.origin != half.origin) {
        return false;
    }
    let (Some(curve), Some(vertex)) = (&edge.curve, body.vertices.get(half.origin)) else {
        return false;
    };
    (0..=8).all(|k| {
        let t = curve.t_start + (curve.t_end - curve.t_start) * f64::from(k) / 8.0;
        curve.geometry.point_at(t).distance_to(&vertex.position) <= linear
    })
}

#[cfg(test)]
#[path = "leftovers_tests.rs"]
mod tests;
