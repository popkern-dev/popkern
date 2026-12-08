//! G4: shallow crossings outside the Newton seeds' basins.

use super::super::intersect_surface_curve_general;
use crate::geometry::curve::{CurveEval, CurveGeometry};
use crate::geometry::intersection::SurfaceCurveIntersection;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

fn roots(found: &[SurfaceCurveIntersection]) -> Vec<f64> {
    found
        .iter()
        .filter_map(|i| match i {
            SurfaceCurveIntersection::Point { t, .. } => Some(*t),
            _ => None,
        })
        .collect()
}

/// A blended box's degree-9 edge crossing a ball at about 8° (corpus
/// SG-X 15029): the grid's Newton seeds, at the segment's middle and
/// at the sample nearest each cell, both fall outside the crossing's
/// basin and the dense solve reported no root (the failing state,
/// before the gap scan); the scan brackets the one sign change.
#[test]
fn shallow_ball_crossing_of_a_nurbs_edge_is_found() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("surface_curve_scan_fixture.json")).unwrap_or_default();
    let surface: SurfaceGeometry =
        serde_json::from_value(fixture["surface"].clone()).expect("surface");
    let curve: CurveGeometry = serde_json::from_value(fixture["curve"].clone()).expect("curve");
    let t_star = fixture["t"].as_f64().unwrap_or(f64::NAN);
    let tol = Tolerance::default();
    let window = ((0.0, std::f64::consts::TAU), (0.0, std::f64::consts::PI));
    let dense = intersect_surface_curve_general(
        &surface,
        window.0,
        window.1,
        &curve,
        (0.0, 1.0),
        &tol,
        true,
    );
    let ts = roots(&dense);
    // The record end the fixture was dumped from lies within its band
    // of the crossing; the root found is on the ball to rounding.
    let near = curve.point_at(t_star);
    let SurfaceGeometry::Sphere { center, radius, .. } = &surface else {
        panic!("the fixture's surface is a sphere");
    };
    assert!(
        ts.iter().any(|&t| {
            let p = curve.point_at(t);
            p.distance_to(&near) < 1e-5 && (p.distance_to(center) - radius).abs() < 1e-9
        }),
        "the crossing near t = {t_star} is found: {ts:?}"
    );
    // The coarse (classification) path keeps its Newton-only answer.
    let coarse = intersect_surface_curve_general(
        &surface,
        window.0,
        window.1,
        &curve,
        (0.0, 1.0),
        &tol,
        false,
    );
    assert!(roots(&coarse).len() <= ts.len());
}
