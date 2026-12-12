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
    assert!(tangential_crossing_certificate(
        &a, &b, &samples, true, &tol
    ));
    assert!(tangential_crossing_certificate(
        &b,
        &a,
        &samples_swapped(&samples),
        true,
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
    assert!(!tangential_crossing_certificate(
        &a, &b, &samples, true, &tol
    ));
}

/// Held within the larger sphere by half a tolerance, the unit sphere
/// stays on one side round any ring near its top: a near-contact blob.
#[test]
fn a_touch_inside_the_tolerance_is_not_a_crossing() {
    let tol = Tolerance::default();
    let c = 0.01 - 0.5 * tol.linear();
    let (a, b) = spheres(c);
    let samples = ring(&a, &b, 1.0 - 2e-5);
    assert!(!tangential_crossing_certificate(
        &a, &b, &samples, true, &tol
    ));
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

/// A thin torus (axis x, major 0.5, minor 0.05) poking `depth` out of
/// the unit sphere at its top, and the loop where they meet sampled in
/// the torus's chart: each ray from the apex bisected for the gap's
/// root. The relative curvatures across the tube (19) and along it
/// (0.82) make the loop an ellipse 4.8 times longer than wide.
fn torus_lens(depth: f64) -> (SurfaceGeometry, SurfaceGeometry, Vec<MarchSample>) {
    let c = 1.0 + depth - 0.55;
    let torus = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, c),
        axis: Vec3::new(1.0, 0.0, 0.0),
        major_radius: 0.5,
        minor_radius: 0.05,
    };
    let sphere = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let (u0, v0) = torus
        .closest_point(&Point3::new(0.0, 0.0, c + 0.55))
        .expect("apex");
    let (lu, lv) = (
        torus.partial_u(u0, v0).length(),
        torus.partial_v(u0, v0).length(),
    );
    let gap = |s: f64, phi: f64| {
        let (u, v) = (u0 + s * phi.cos() / lu, v0 + s * phi.sin() / lv);
        (
            u,
            v,
            torus
                .point_at(u, v)
                .distance_to(&Point3::new(0.0, 0.0, 0.0))
                - 1.0,
        )
    };
    let samples = (0..=64)
        .map(|k| {
            // Started off the axes, so no probed sample sits at an end
            // of the ellipse.
            let phi = std::f64::consts::TAU * (k as f64 + 0.3) / 64.0;
            let (mut lo, mut hi) = (0.0, 0.01);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if gap(mid, phi).2 > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let (u1, v1, _) = gap(lo, phi);
            let point = torus.point_at(u1, v1);
            let (u2, v2) = sphere.closest_point(&point).expect("on the sphere");
            MarchSample {
                u1,
                v1,
                u2,
                v2,
                point,
            }
        })
        .collect();
    (torus, sphere, samples)
}

/// An elliptic loop two tolerances deep is a crossing in either operand
/// order: the probes at the loop's centre and outside it read the lens.
/// Negative control: probed across the trace alone (the open-trace rule)
/// the inward probe crosses the loop's narrow side and the lens reads as
/// a blob (scene 12533: B − A served empty with the torus first).
#[test]
fn an_elliptic_loop_two_tolerances_deep_is_a_crossing_by_its_inside() {
    let tol = Tolerance::default();
    let (torus, sphere, samples) = torus_lens(2.0 * tol.linear());
    assert!(tangential_crossing_certificate(
        &torus, &sphere, &samples, true, &tol
    ));
    assert!(tangential_crossing_certificate(
        &sphere,
        &torus,
        &samples_swapped(&samples),
        true,
        &tol
    ));
    assert!(!tangential_crossing_certificate(
        &torus, &sphere, &samples, false, &tol
    ));
}

/// The same loop poking out by under the tolerance is no crossing.
#[test]
fn an_elliptic_loop_within_the_tolerance_is_not_a_crossing() {
    let tol = Tolerance::default();
    let (torus, sphere, samples) = torus_lens(0.8 * tol.linear());
    assert!(!tangential_crossing_certificate(
        &torus, &sphere, &samples, true, &tol
    ));
}

/// The lens on two free-form surfaces (the torus and sphere as exact
/// rational NURBS): no analytic side, so the gap is measured by
/// projection, and the closed loop is a crossing in either order where
/// it is two tolerances deep and none under the tolerance. Negative
/// control: an open trace on two free-form surfaces stays silent.
#[test]
fn a_free_form_lens_is_decided_by_projection() {
    let tol = Tolerance::default();
    let as_nurbs = |depth: f64| {
        let (torus, sphere, samples) = torus_lens(depth);
        let (t, s) = (
            SurfaceGeometry::Nurbs(torus.to_nurbs()),
            SurfaceGeometry::Nurbs(sphere.to_nurbs()),
        );
        let samples: Vec<MarchSample> = samples
            .iter()
            .map(|m| {
                let (u1, v1) = t.closest_point(&m.point).expect("on the torus");
                let (u2, v2) = s.closest_point(&m.point).expect("on the sphere");
                MarchSample {
                    u1,
                    v1,
                    u2,
                    v2,
                    point: m.point,
                }
            })
            .collect();
        (t, s, samples)
    };
    let (t, s, samples) = as_nurbs(2.0 * tol.linear());
    assert!(tangential_crossing_certificate(
        &t, &s, &samples, true, &tol
    ));
    assert!(tangential_crossing_certificate(
        &s,
        &t,
        &samples_swapped(&samples),
        true,
        &tol
    ));
    assert!(!tangential_crossing_certificate(
        &t, &s, &samples, false, &tol
    ));
    let (t, s, samples) = as_nurbs(0.8 * tol.linear());
    assert!(!tangential_crossing_certificate(
        &t, &s, &samples, true, &tol
    ));
}
