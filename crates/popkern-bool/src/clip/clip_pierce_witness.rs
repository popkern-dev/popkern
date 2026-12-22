//! Crossings the pierce inventory missed, witnessed by the tuned windows
//! (PK-1401).
//!
//! The pierce override replaces the tuned windows on the premise that its
//! inventory, each boundary edge met with the other surface, is complete. A
//! solve that finds one of an edge's two crossings breaks it: a fillet's rim
//! crossed a revolved free-form wall twice 0.13 apart, the second crossing
//! was missed, and the override dropped the right window past it (a rounded
//! block and a NURBS tube, TR-X 15692). A tuned window's bound is a claim of
//! a crossing. Where the inventory has none, the claim is tried: the bound is
//! put on the nearest boundary edge, solved onto the three surfaces meeting
//! there, and joins the inventory when that point lies on the edge, on the
//! other surface and on the record beside the bound.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval, closest_point_in_window};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::clip_endpoint_far::project_onto_curve_dense;
use crate::clip_endpoint_refine::trim_boundary_edges;

/// Share of the record's span within which a crossing is the bound's: the
/// closeness the override compares windows by.
const BESIDE: f64 = 1e-3;

/// Tolerances a record's fitted curve may pass from a crossing on it.
const RECORD_FIT: f64 = 10.0;

/// The crossings `windows`' bounds witness that `junctions` lacks.
pub(super) fn witnessed_crossings(
    (brep_a, face_a): (&BRep, FaceHandle),
    (brep_b, face_b): (&BRep, FaceHandle),
    curve: &CurveOnSurface,
    windows: &[(f64, f64)],
    junctions: &[(f64, Point3)],
) -> Vec<(f64, Point3)> {
    let (t0, t1) = curve.curve_3d.parameter_range();
    let near = (t1 - t0).abs() * BESIDE;
    let mut out: Vec<(f64, Point3)> = Vec::new();
    for bound in windows.iter().flat_map(|w| [w.0, w.1]) {
        let known = |t: f64| (t - bound).abs() <= near;
        if known(t0) || known(t1) || junctions.iter().chain(&out).any(|j| known(j.0)) {
            continue;
        }
        let found = crossing_beside((brep_a, face_a), (brep_b, face_b), curve, bound, near)
            .or_else(|| crossing_beside((brep_b, face_b), (brep_a, face_a), curve, bound, near));
        out.extend(found);
    }
    out
}

/// The crossing of `curve` with the boundary edge of `x`'s face nearest its
/// point at `bound`, solved onto the other face's surface; `None` where it
/// is no crossing beside `bound`.
fn crossing_beside(
    (x, face): (&BRep, FaceHandle),
    (other, other_face): (&BRep, FaceHandle),
    curve: &CurveOnSurface,
    bound: f64,
    near: f64,
) -> Option<(f64, Point3)> {
    let surface = &other.faces.get(other_face)?.surface.as_ref()?.geometry;
    let p = curve.curve_3d.point_at(bound);
    let (eh, foot) = trim_boundary_edges(x, face)
        .into_iter()
        .filter_map(|eh| {
            let c = x.edges.get(eh)?.curve.as_ref()?;
            let (lo, hi) = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
            let t = closest_point_in_window(&c.geometry, &p, lo, hi);
            Some((eh, c.geometry.point_at(t)))
        })
        .min_by(|a, b| a.1.distance_to(&p).total_cmp(&b.1.distance_to(&p)))?;
    let q = crate::clip_triple_junction::refine_to_triple_point(
        x,
        eh,
        surface,
        foot,
        &Tolerance::default(),
    );
    let c = x.edges.get(eh)?.curve.as_ref()?;
    let (lo, hi) = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
    let on_edge = c
        .geometry
        .point_at(closest_point_in_window(&c.geometry, &q, lo, hi))
        .distance_to(&q);
    let (u, v) = surface.closest_point(&q)?;
    let on_surface = surface.point_at(u, v).distance_to(&q);
    let t = project_onto_curve_dense(&curve.curve_3d, &q)?;
    let on_record = curve.curve_3d.point_at(t).distance_to(&q);
    let within = |d: f64| Tolerance::default().within_linear(d);
    (within(on_edge)
        && within(on_surface)
        && within(on_record / RECORD_FIT)
        && (t - bound).abs() <= near)
        .then_some((t, q))
}
