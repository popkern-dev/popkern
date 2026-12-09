use super::*;
use crate::geometry::{Point3, Vec3};

/// A unit sphere and one of radius 1.01 holding it, the larger's centre
/// `c` below the smaller's on the z axis.
fn spheres(c: f64) -> (SurfaceGeometry, SurfaceGeometry) {
    let axis = Vec3::new(0.0, 0.0, 1.0);
    (
        SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, 0.0),
            radius: 1.0,
            axis,
        },
        SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, -c),
            radius: 1.01,
            axis,
        },
    )
}

/// Samples round the circle of latitude `z` on the unit sphere, both
/// surfaces' parameters by their closest points.
fn ring(a: &SurfaceGeometry, b: &SurfaceGeometry, z: f64) -> Vec<MarchSample> {
    let rho = (1.0 - z * z).sqrt();
    (0..=64)
        .map(|k| {
            let t = std::f64::consts::TAU * k as f64 / 64.0;
            let point = Point3::new(rho * t.cos(), rho * t.sin(), z);
            let (u1, v1) = a.closest_point(&point).expect("on a");
            let (u2, v2) = b.closest_point(&point).expect("near b");
            MarchSample {
                u1,
                v1,
                u2,
                v2,
                point,
            }
        })
        .collect()
}

/// The unit sphere poking two tolerances out of the larger one meets it
/// in a loop of radius 0.02 inside which the gap is never deeper than
/// two tolerances: past the linear reach it is an overlap (PK-1131), and
/// the rescue seeds it as one, so the certificate decides the probes'
/// sides at that reach, not at a margin of two tolerances the loop's
/// inside never reaches (measured: a sphere two tolerances into a NURBS
/// face it lies in traced its loop, probes 7.3e-7 inside and 1.5e-5
/// outside, read a near-contact blob and consumed the rescue's seeds on
/// it, scene 791).
#[test]
fn a_loop_two_tolerances_deep_is_certified_a_crossing() {
    let tol = Tolerance::default();
    let c = 0.01 + 2.0 * tol.linear();
    let (a, b) = spheres(c);
    let samples = ring(&a, &b, latitude(c));
    assert!(tangential_crossing_certificate(&a, &b, &samples, &tol));
    assert!(tangential_crossing_certificate(
        &b,
        &a,
        &samples_swapped(&samples),
        &tol
    ));
}

/// Poking out by under the tolerance, the unit sphere meets the larger
/// one in a loop only within the linear reach: one place, not a crossing.
#[test]
fn an_overlap_within_the_tolerance_is_not_a_crossing() {
    let tol = Tolerance::default();
    let c = 0.01 + 0.8 * tol.linear();
    let (a, b) = spheres(c);
    let samples = ring(&a, &b, latitude(c));
    assert!(!tangential_crossing_certificate(&a, &b, &samples, &tol));
}

/// Held within the larger sphere by half a tolerance, the unit sphere
/// stays on one side round any ring near its top: a near-contact blob.
#[test]
fn a_touch_inside_the_tolerance_is_not_a_crossing() {
    let tol = Tolerance::default();
    let c = 0.01 - 0.5 * tol.linear();
    let (a, b) = spheres(c);
    let samples = ring(&a, &b, 1.0 - 2e-5);
    assert!(!tangential_crossing_certificate(&a, &b, &samples, &tol));
}

/// The latitude where the unit sphere meets the larger one centred `c`
/// below it: `1 + 2 c z + c² = 1.01²`.
fn latitude(c: f64) -> f64 {
    (1.01f64 * 1.01 - 1.0 - c * c) / (2.0 * c)
}

fn samples_swapped(samples: &[MarchSample]) -> Vec<MarchSample> {
    samples
        .iter()
        .map(|s| MarchSample {
            u1: s.u2,
            v1: s.v2,
            u2: s.u1,
            v2: s.v1,
            point: s.point,
        })
        .collect()
}
