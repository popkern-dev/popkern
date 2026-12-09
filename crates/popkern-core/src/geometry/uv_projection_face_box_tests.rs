//! The covering arc of a periodic parameter (G4).

use super::*;
use crate::geometry::Vec3;

#[test]
fn covering_arc_is_the_complement_of_the_widest_gap() {
    let p = std::f64::consts::TAU;
    // Values straddling the seam: the arc runs across it.
    let (lo, hi) = covering_arc(vec![6.0, 6.2, 0.1, 0.3], p).unwrap();
    assert!(
        (lo - 6.0).abs() < 1e-12 && (hi - (0.3 + p)).abs() < 1e-12,
        "{lo} {hi}"
    );
    // Values clear of the seam: the plain min and max.
    let (lo, hi) = covering_arc(vec![1.0, 2.0, 1.5], p).unwrap();
    assert!(
        (lo - 1.0).abs() < 1e-12 && (hi - 2.0).abs() < 1e-12,
        "{lo} {hi}"
    );
    // Negative values read on their branch.
    let (lo, hi) = covering_arc(vec![-0.2, 0.2], p).unwrap();
    assert!(
        (lo - (p - 0.2)).abs() < 1e-12 && (hi - (p + 0.2)).abs() < 1e-12,
        "{lo} {hi}"
    );
    assert!(covering_arc(Vec::new(), p).is_none());
}

/// A torus patch spanning u in [-0.3, 0.4]: the min and max box of its
/// points is the complement (the failing state: the edge-face scan's
/// trim box rejected crossings on the patch), the covering box the
/// patch.
#[test]
fn torus_patch_across_the_seam_boxes_itself() {
    let surface = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 3.0,
        minor_radius: 1.0,
    };
    let mut points = Vec::new();
    for i in 0..=7 {
        let u = -0.3 + 0.7 * i as f64 / 7.0;
        for v in [1.6, 3.0] {
            points.push(surface.point_at(u, v));
        }
    }
    let plain = exact_bounded_parameter_range(&points, &surface);
    let (u_lo, u_hi) = plain.0;
    assert!(
        u_hi - u_lo > 5.0,
        "min and max box the complement: {plain:?}"
    );
    let ((lo, hi), (v_lo, v_hi)) = covering_parameter_range(&points, &surface);
    let tau = std::f64::consts::TAU;
    assert!(
        (lo - (tau - 0.3)).abs() < 1e-6 && (hi - (tau + 0.4)).abs() < 1e-6,
        "{lo} {hi}"
    );
    assert!(
        (v_lo - 1.6).abs() < 1e-6 && (v_hi - 3.0).abs() < 1e-6,
        "{v_lo} {v_hi}"
    );
}
