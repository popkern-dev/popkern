//! The anchored walk on a clamped chart closed by its geometry.

use super::*;
use crate::geometry::curve::CurveGeometry;
use crate::geometry::{NurbsCurve, Vec3};

/// A clamped cylinder of radius 31 about the x axis, its angle in v
/// (`revolution_surface`: no evaluation period), and the seam-side half
/// circle at x = 21 running from the seam at the top of v into the chart,
/// as io1-tc-214's imported edge did.
fn seam_side_half_circle() -> (SurfaceGeometry, CurveOnEdge, (f64, f64)) {
    let profile = NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(0.0, 31.0, 0.0), Point3::new(42.0, 31.0, 0.0)],
        weights: vec![1.0, 1.0],
    };
    let nurbs = crate::geometry::revolution::revolution_surface(
        &profile,
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(1.0, 0.0, 0.0),
        std::f64::consts::TAU,
    )
    .unwrap_or_else(|e| panic!("revolution: {e}"));
    let surface = SurfaceGeometry::Nurbs(nurbs.clone());
    let ((_, _), (v0, v1)) = surface.parameter_range();
    let curve = CurveOnEdge {
        geometry: CurveGeometry::Nurbs(nurbs.iso_curve_at_u(0.5)),
        t_start: v0,
        t_end: v1,
    };
    (surface, curve, (v0, v1))
}

/// The walk from the seam copy `from` to the chart's middle, its seeds
/// as the recompute seats them; asserts the v track runs monotonically
/// from `from` (no sample on the other copy of the seam).
fn walk_from_seam(from_top: bool) {
    let (surface, curve, (v0, v1)) = seam_side_half_circle();
    let v_mid = 0.5 * (v0 + v1);
    let from = if from_top { v1 } else { v0 };
    // The seam point as evaluated at the OTHER copy: one point in space,
    // whose cold projection lands on that copy by its last bits (the
    // imported origin projected to v = 0 where its edge left v = 2π).
    let origin = curve.geometry.point_at(if from_top { v0 } else { v1 });
    assert!(origin.distance_to(&curve.geometry.point_at(from)) < 1e-9);
    let dest = curve.geometry.point_at(v_mid);
    let seeds = ((0.5, from), (0.5, v_mid));
    let fractions: Vec<f64> = (0..=22).map(|i| i as f64 / 22.0).collect();
    let uv = anchored_uv_samples(
        &surface,
        &curve,
        (from, v_mid),
        origin,
        dest,
        seeds,
        &fractions,
    );
    assert_eq!(uv.len(), fractions.len(), "every sample projects");
    assert!(
        (uv[0].y - from).abs() < 1e-9,
        "the walk starts on v = {from}, not {}",
        uv[0].y
    );
    let sign = if from_top { -1.0 } else { 1.0 };
    for (i, w) in uv.windows(2).enumerate() {
        assert!(
            sign * (w[1].y - w[0].y) >= -1e-9,
            "v must run monotonically from the seam copy {from}: sample {i} {} then {}",
            w[0].y,
            w[1].y
        );
    }
}

#[test]
fn a_walk_leaving_the_seam_starts_on_the_copy_it_leaves_into() {
    walk_from_seam(true);
    walk_from_seam(false);
}
