use std::f64::consts::TAU;

use super::split_samples_at_period_jumps;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// Samples of the circle a flat plane cuts from a unit cylinder.
fn circle(angles: &[f64]) -> (Vec<MarchSample>, SurfaceGeometry, SurfaceGeometry) {
    let cylinder = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
    };
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.5),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let samples = angles
        .iter()
        .map(|&u1| {
            let point = cylinder.point_at(u1, 0.5);
            MarchSample {
                u1,
                v1: 0.5,
                u2: point.x,
                v2: point.y,
                point,
            }
        })
        .collect();
    (samples, cylinder, plane)
}

/// A sample standing on the seam is the crossing: both pieces end on it,
/// with no gap a step long between them and no span of no length.
#[test]
fn a_sample_on_the_seam_ends_both_pieces() {
    for angles in [
        [TAU - 0.2, TAU - 0.1, 0.0, 0.1],
        [0.2, 0.1, 0.0, TAU - 0.1],
        [TAU - 0.2, TAU - 0.1, 1.0e-10, 0.1],
    ] {
        let (samples, cylinder, plane) = circle(&angles);
        let pieces =
            split_samples_at_period_jumps(samples, &cylinder, &plane, &Tolerance::default());
        assert_eq!(pieces.len(), 2, "{angles:?}");
        let (tail, head) = (pieces[0].last().unwrap(), &pieces[1][0]);
        assert_eq!(tail.point, head.point, "{angles:?}");
        assert!((tail.u1 - head.u1).abs() - TAU < 1.0e-9);
        for piece in &pieces {
            for pair in piece.windows(2) {
                assert!(pair[0].point.distance_to(&pair[1].point) > 0.05);
            }
        }
        assert_eq!(pieces[0].len() + pieces[1].len(), 5, "{angles:?}");
    }
}
