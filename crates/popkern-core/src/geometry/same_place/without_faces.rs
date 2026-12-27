//! The question asked without two faces to ask it of: of surfaces round
//! some points, and of windows of two charts.

use super::{Area, FINE_STATIONS, Over, Window, ask, one_surface, shared_box};
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::bounded_parameter_range;
use crate::geometry::{Point3, Vec3};

/// Whether one simple surface carries both `a` and `b` round `points`: two
/// of one kind (a chart is not asked about), no spline.
pub fn carries_both(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    points: &[Point3],
    reach: f64,
) -> bool {
    if a.is_free_form() || std::mem::discriminant(a) != std::mem::discriminant(b) {
        return false;
    }
    let Some(reach_box) = Aabb::from_points(points) else {
        return false;
    };
    let covers = |_: (f64, f64)| true;
    let area = |surface| Area {
        surface,
        window: bounded_parameter_range(points, surface),
        reach_box: reach_box.clone(),
        boundary: points.to_vec(),
        covers: &covers,
    };
    one_surface(&area(a), &area(b), reach).same().is_some()
}

/// Whether two windows of surfaces are one place wherever both reach: the
/// curve solver's question, which has no faces to ask about.
pub(crate) fn windows_are_one(
    (a, window_a): (&SurfaceGeometry, Window),
    (b, window_b): (&SurfaceGeometry, Window),
    reach: f64,
) -> bool {
    let covers = |_: (f64, f64)| true;
    let area = |surface, window| {
        Some(Area {
            surface,
            window,
            reach_box: window_box(surface, window)?,
            boundary: Vec::new(),
            covers: &covers,
        })
    };
    let (Some(a), Some(b)) = (area(a, window_a), area(b, window_b)) else {
        return false;
    };
    let Some(within) = shared_box(&a.reach_box, &b.reach_box, reach) else {
        return false;
    };
    let over = Over {
        within,
        parts: false,
        whole: false,
        windows: true,
        reach,
    };
    ask(&a, &b, &over).same().is_some()
}

/// A box round a window of a surface, from points of it and what a surface
/// bends between them; `None` for a window without an end.
fn window_box(surface: &SurfaceGeometry, window: Window) -> Option<Aabb> {
    let ((u0, u1), (v0, v1)) = window;
    if ![u0, u1, v0, v1].iter().all(|x| x.is_finite()) || u0 >= u1 || v0 >= v1 {
        return None;
    }
    let n = FINE_STATIONS - 1;
    let along = |lo: f64, hi: f64, i: usize| lo + (hi - lo) * i as f64 / n as f64;
    let points: Vec<Point3> = (0..=n)
        .flat_map(|i| (0..=n).map(move |j| (i, j)))
        .map(|(i, j)| surface.point_at(along(u0, u1, i), along(v0, v1, j)))
        .collect();
    let b = Aabb::from_points(&points)?;
    // A round turn in twelve steps rises 0.035 of its radius between two.
    let pad = 0.02 * b.diagonal();
    let out = Vec3::new(pad, pad, pad);
    Some(Aabb {
        min: b.min - out,
        max: b.max + out,
    })
}
