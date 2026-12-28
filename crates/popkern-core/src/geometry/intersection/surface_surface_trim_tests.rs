use super::trim_to_windows;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// A curve along the floor window's edge, its samples straying over the edge
/// by rounding, is cut where it leaves the window across: at the corners,
/// not at the first sample that rounded inwards.
#[test]
fn a_curve_riding_a_window_edge_ends_at_the_corners() {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let plane = |normal, u_axis, v_axis| SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal,
        u_axis,
        v_axis,
    };
    let (floor, wall) = (plane(z, x, y), plane(-y, x, z));
    let samples: Vec<MarchSample> = (-1..=11)
        .map(|i| {
            let along = 0.1 * f64::from(i) + 0.03;
            // Inwards for the middle five samples only.
            let stray = if (4..9).contains(&i) {
                1.0e-13
            } else {
                -1.0e-13
            };
            MarchSample {
                u1: along,
                v1: stray,
                u2: along,
                v2: 0.0,
                point: Point3::new(along, stray, 0.0),
            }
        })
        .collect();
    let (near, far) = ((0.0, 1.0), (-2.0, 2.0));
    let tolerance = Tolerance::default();
    let kept = trim_to_windows(&samples, &floor, near, near, &wall, far, far, &tolerance);
    let (first, last) = (&kept[0], &kept[kept.len() - 1]);
    assert!(first.u1.abs() < 1.0e-9, "starts at {}", first.u1);
    assert!((last.u1 - 1.0).abs() < 1.0e-9, "ends at {}", last.u1);
    assert!(kept.iter().all(|s| s.v1 >= 0.0));
}

/// A curve round a strip of a cylinder, an eighth of a turn wide, stops at
/// the strip's sides: the window bounds it though the chart has a period.
/// Taken for free, it ran on past both, and a crossing a hair before the
/// first side was named at the far one.
#[test]
fn a_strip_under_a_period_bounds_the_curve() {
    let strip = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
    };
    let floor = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let samples: Vec<MarchSample> = (0..=20)
        .map(|i| {
            let u = 0.05 * f64::from(i);
            let point = strip.point_at(u, 0.0);
            MarchSample {
                u1: u,
                v1: 0.0,
                u2: point.x,
                v2: point.y,
                point,
            }
        })
        .collect();
    let (window, wide) = ((0.12, 0.88), (-2.0, 2.0));
    let tolerance = Tolerance::default();
    let kept = trim_to_windows(
        &samples, &strip, window, wide, &floor, wide, wide, &tolerance,
    );
    let ends = [kept[0].u1, kept[kept.len() - 1].u1];
    assert!((ends[0] - window.0).abs() < 1.0e-9, "starts at {}", ends[0]);
    assert!((ends[1] - window.1).abs() < 1.0e-9, "ends at {}", ends[1]);
}

/// A circle that rises over the floor window's edge between two samples and
/// sinks back is cut at both of its crossings: the first solve, started from
/// the one sample inside, stood beside the second crossing and slid to it.
#[test]
fn a_dip_over_a_window_edge_keeps_both_crossings() {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let floor = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: z,
        u_axis: x,
        v_axis: y,
    };
    // Its top stands 0.02 over the edge y = 0.
    let post = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, -0.98, 0.0),
        axis: z,
        radius: 1.0,
    };
    let half = (1.0_f64 - 0.98 * 0.98).sqrt();
    let sample = |across: f64| {
        let turn = (1.0 - across * across).sqrt().atan2(across);
        MarchSample {
            u1: across,
            v1: turn.sin() - 0.98,
            u2: turn,
            v2: 0.0,
            point: post.point_at(turn, 0.0),
        }
    };
    let samples = [sample(-0.6), sample(0.95 * half), sample(0.6)];
    let tolerance = Tolerance::default();
    let kept = trim_to_windows(
        &samples,
        &floor,
        (-1.0, 1.0),
        (0.0, 1.0),
        &post,
        (0.0, std::f64::consts::TAU),
        (-1.0, 1.0),
        &tolerance,
    );
    let (first, last) = (&kept[0], &kept[kept.len() - 1]);
    assert!((first.u1 + half).abs() < 1.0e-8, "starts at {}", first.u1);
    assert!((last.u1 - half).abs() < 1.0e-8, "ends at {}", last.u1);
}
