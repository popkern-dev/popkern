//! Tests for line-torus intersection.

use crate::geometry::intersection::SurfaceCurveIntersection;
use crate::geometry::intersection::line_torus::intersect_line_torus;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use std::f64::consts::TAU;

#[test]
fn line_through_torus_four_points() {
    // Line through the center of a torus, perpendicular to axis
    // Should hit the torus 4 times (enter outer tube, exit inner, enter inner, exit outer)
    let r = intersect_line_torus(
        &Point3::new(-5.0, 0.0, 0.0),
        &Vec3::new(1.0, 0.0, 0.0),
        (-5.0, 10.0),
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(0.0, 0.0, 1.0),
        3.0,
        1.0, // major=3, minor=1
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    assert_eq!(
        r.len(),
        4,
        "expected 4 intersections, got {}: {:?}",
        r.len(),
        r
    );

    // Verify the t values correspond to the expected hit points:
    // Outer ring at x = -(R+r) = -4, inner at x = -(R-r) = -2,
    // then inner at x = R-r = 2, outer at x = R+r = 4.
    let t_values: Vec<f64> = r
        .iter()
        .map(|i| match i {
            SurfaceCurveIntersection::Point { t, .. } => *t,
            _ => panic!("expected Point"),
        })
        .collect();

    // Line origin is at x=-5, direction is (1,0,0), so t = x - (-5) = x + 5
    let expected_t = [1.0, 3.0, 7.0, 9.0]; // x = -4, -2, 2, 4
    for (actual, expected) in t_values.iter().zip(expected_t.iter()) {
        assert!(
            (actual - expected).abs() < 1e-6,
            "expected t={}, got t={}",
            expected,
            actual
        );
    }
}

#[test]
fn line_missing_torus() {
    // Line far above the torus
    let r = intersect_line_torus(
        &Point3::new(-5.0, 0.0, 10.0),
        &Vec3::new(1.0, 0.0, 0.0),
        (-5.0, 10.0),
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(0.0, 0.0, 1.0),
        3.0,
        1.0,
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    assert!(r.is_empty(), "expected no intersections, got {}", r.len());
}

#[test]
fn line_tangent_to_torus() {
    // Line tangent to the outer edge of the torus at y = R+r = 4
    let r = intersect_line_torus(
        &Point3::new(-5.0, 4.0, 0.0),
        &Vec3::new(1.0, 0.0, 0.0),
        (-5.0, 10.0),
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(0.0, 0.0, 1.0),
        3.0,
        1.0,
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    // Tangent to outer edge at y=4 = R+r = 3+1
    assert!(
        r.len() <= 2,
        "tangent should give at most 2 intersections, got {}",
        r.len()
    );
}

#[test]
fn line_two_points_through_tube() {
    // Line parallel to axis, passing through the tube at x=R=3, y=0
    // Should hit twice: top and bottom of the tube.
    let r = intersect_line_torus(
        &Point3::new(3.0, 0.0, -5.0),
        &Vec3::new(0.0, 0.0, 1.0),
        (-5.0, 10.0),
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(0.0, 0.0, 1.0),
        3.0,
        1.0,
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    assert_eq!(
        r.len(),
        2,
        "expected 2 intersections, got {}: {:?}",
        r.len(),
        r
    );

    // Should hit at z = -1 and z = 1 (tube centered at distance R from axis)
    let t_values: Vec<f64> = r
        .iter()
        .map(|i| match i {
            SurfaceCurveIntersection::Point { t, .. } => *t,
            _ => panic!("expected Point"),
        })
        .collect();
    // Line origin z=-5, dir (0,0,1), so t = z + 5
    assert!(
        (t_values[0] - 4.0).abs() < 1e-6,
        "expected t=4, got {}",
        t_values[0]
    );
    assert!(
        (t_values[1] - 6.0).abs() < 1e-6,
        "expected t=6, got {}",
        t_values[1]
    );
}

#[test]
fn tilted_torus_axis() {
    // Torus with axis along Y instead of Z — verify the rotation works
    let r = intersect_line_torus(
        &Point3::new(-5.0, 0.0, 0.0),
        &Vec3::new(1.0, 0.0, 0.0),
        (-5.0, 10.0),
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(0.0, 1.0, 0.0), // axis along Y
        3.0,
        1.0,
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    // Line in XZ plane through center, perpendicular to Y axis
    // Same geometry as the 4-point test, just rotated
    assert_eq!(
        r.len(),
        4,
        "expected 4 intersections with Y-axis torus, got {}",
        r.len()
    );
}

#[test]
fn offset_torus_center() {
    // Torus centered at (10, 0, 0), line through its center along X
    let r = intersect_line_torus(
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(1.0, 0.0, 0.0),
        (0.0, 20.0),
        &Point3::new(10.0, 0.0, 0.0),
        &Vec3::new(0.0, 0.0, 1.0),
        3.0,
        1.0,
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    assert_eq!(r.len(), 4, "expected 4 intersections, got {}", r.len());

    let t_values: Vec<f64> = r
        .iter()
        .map(|i| match i {
            SurfaceCurveIntersection::Point { t, .. } => *t,
            _ => panic!("expected Point"),
        })
        .collect();
    // Hits at x = 10-4, 10-2, 10+2, 10+4 → t = 6, 8, 12, 14
    let expected = [6.0, 8.0, 12.0, 14.0];
    for (actual, exp) in t_values.iter().zip(expected.iter()) {
        assert!(
            (actual - exp).abs() < 1e-6,
            "expected t={}, got t={}",
            exp,
            actual
        );
    }
}

/// A torus and a line scaled together cross at the same parameters
/// (scaled) and points: the root bands are relative to the torus's
/// size in the line's parameter (G4). The failing state: at a
/// millimetre scale on a unit direction the monic quartic's values
/// near each root fell under the absolute zero band, every sample there
/// read as a root, and a crossing came back as several 1e-10 apart.
#[test]
fn a_scaled_torus_and_line_cross_at_the_scaled_parameters() {
    let roots = |s: f64| -> Vec<(f64, Point3)> {
        intersect_line_torus(
            &Point3::new(-5.0 * s, 0.4 * s, 0.3 * s),
            &Vec3::new(1.0, 0.05, -0.02)
                .normalized()
                .unwrap_or(Vec3::new(1.0, 0.0, 0.0)),
            (-s, 12.0 * s),
            &Point3::new(0.0, 0.0, 0.0),
            &Vec3::new(0.0, 0.0, 1.0),
            3.0 * s,
            1.0 * s,
            (0.0, TAU),
            (0.0, TAU),
            &Tolerance::default(),
        )
        .expect("settled")
        .into_iter()
        .filter_map(|i| match i {
            SurfaceCurveIntersection::Point { t, point, .. } => Some((t, point)),
            _ => None,
        })
        .collect()
    };
    let unit = roots(1.0);
    assert_eq!(unit.len(), 4, "{unit:?}");
    for s in [1e-3, 1e-2, 1e3] {
        let scaled = roots(s);
        assert_eq!(scaled.len(), 4, "scale {s}: {scaled:?}");
        for ((t, p), (t1, p1)) in scaled.iter().zip(&unit) {
            assert!((t / s - t1).abs() < 1e-9, "scale {s}: t {t} vs {t1}");
            let back = Point3::new(p.x / s, p.y / s, p.z / s);
            assert!(back.distance_to(p1) < 1e-9, "scale {s}: {back:?} vs {p1:?}");
        }
    }
}

/// The parameters where a line meets a torus of radii `size` and a third
/// of it, turned and moved with the line.
fn met(size: f64, origin: Point3, direction: Vec3, turn: f64) -> Vec<f64> {
    let about = Vec3::new(0.6, 0.0, 0.8);
    let turned = |v: Vec3| {
        let along = about * v.dot(&about);
        along + (v - along) * turn.cos() + about.cross(&v) * turn.sin()
    };
    let centre = Vec3::new(0.3, -0.7, 0.2) * (if turn == 0.0 { 0.0 } else { size });
    let zero = Point3::new(0.0, 0.0, 0.0);
    let hits = intersect_line_torus(
        &(zero + centre + turned(origin - zero)),
        &turned(direction),
        (-1e3, 1e3),
        &(zero + centre),
        &turned(Vec3::Z),
        size,
        size / 3.0,
        (0.0, TAU),
        (0.0, TAU),
        &Tolerance::default(),
    )
    .expect("settled");
    hits.iter()
        .map(|hit| match hit {
            SurfaceCurveIntersection::Point { t, .. } => *t,
            SurfaceCurveIntersection::Overlap { .. } => panic!("no line lies in a torus"),
        })
        .collect()
}

/// A line resting on a torus's outside touches it once; one less than a
/// tolerance deep does too; one a hundred deep crosses twice; one clear of
/// it misses. At any size, turned any way. The former solver looked for
/// changes of sign between samples: a resting line met nothing, or two
/// places a rounding apart.
#[test]
fn a_line_near_the_surface_touches_by_distance() {
    for size in [1e-3, 1e-2, 1.0] {
        for turn in [0.0, 0.7, 2.3] {
            let beside = |deep: f64| {
                let x = size + size / 3.0 - deep;
                met(
                    size,
                    Point3::new(x, -0.2 * size, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    turn,
                )
            };
            for deep in [0.0, 1e-9] {
                let hits = beside(deep);
                assert_eq!(hits.len(), 1, "{size} {turn} {deep}: {hits:?}");
                assert!((hits[0] - 0.2 * size).abs() < 1e-7 * size, "{hits:?}");
            }
            let hits = beside(1e-6);
            let half = (2.0 * (size + size / 3.0) * 1e-6 - 1e-12_f64).sqrt();
            assert_eq!(hits.len(), 2, "{size} {turn}: {hits:?}");
            assert!(
                (hits[1] - hits[0] - 2.0 * half).abs() < 1e-6 * half,
                "{hits:?}"
            );
            assert!(beside(-1e-9).is_empty(), "{size} {turn}");
        }
    }
}

/// A line resting on the top of the ring, along it, has all four roots in
/// one place, and one across the top has two in each of two places.
#[test]
fn a_line_resting_on_the_top_touches() {
    for turn in [0.0, 0.7, 2.3] {
        let along = met(
            1.0,
            Point3::new(1.0, -0.4, 1.0 / 3.0),
            Vec3::new(0.0, 1.0, 0.0),
            turn,
        );
        assert_eq!(along.len(), 1, "{turn}: {along:?}");
        // The four roots are one: the place is known to a quarter of the
        // digits, the distance to all of them.
        assert!((along[0] - 0.4).abs() < 1e-3, "{along:?}");
        let across = met(
            1.0,
            Point3::new(-2.0, 0.0, 1.0 / 3.0),
            Vec3::new(1.0, 0.0, 0.0),
            turn,
        );
        assert_eq!(across.len(), 2, "{turn}: {across:?}");
        assert!((across[0] - 1.0).abs() < 1e-7 && (across[1] - 3.0).abs() < 1e-7);
    }
}

/// A line through the ring's hole that rests on its waist from inside the
/// tube touches there and crosses where it leaves the tube.
#[test]
fn a_line_touching_from_inside_the_tube_touches_once() {
    for turn in [0.0, 0.7, 2.3] {
        let hits = met(
            1.0,
            Point3::new(2.0 / 3.0, -2.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            turn,
        );
        let half = ((4.0_f64 / 3.0).powi(2) - (2.0_f64 / 3.0).powi(2)).sqrt();
        assert_eq!(hits.len(), 3, "{turn}: {hits:?}");
        for (hit, expected) in hits.iter().zip([2.0 - half, 2.0, 2.0 + half]) {
            assert!((hit - expected).abs() < 1e-7, "{turn}: {hits:?}");
        }
    }
}

/// A line whose origin is far away meets the torus where a near one does.
#[test]
fn a_far_origin_costs_no_contact() {
    for back in [1.0, 100.0, 400.0] {
        let from = Point3::new(-back, 0.05, 0.1);
        let hits = met(0.01, from, Vec3::new(1.0, 0.0, 0.0), 0.0);
        assert!(hits.is_empty(), "{hits:?}");
        let hits = met(
            0.01,
            Point3::new(-back, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            0.7,
        );
        assert_eq!(hits.len(), 4, "{back}: {hits:?}");
    }
}
