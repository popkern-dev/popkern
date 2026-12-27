//! A plane tangent to a torus at its inner equator (a hyperbolic point),
//! opened from the tangency within the tolerance either way, crosses
//! itself there: its loops meet at the point halfway to the tangency.

use super::pair_oracle::met;
use crate::geometry::curve::CurveEval;
use crate::geometry::intersection::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use std::f64::consts::TAU;

/// What the table answers for a plane and a ring.
fn try_plane_torus(
    a: &SurfaceGeometry,
    ua: (f64, f64),
    va: (f64, f64),
    b: &SurfaceGeometry,
    ub: (f64, f64),
    vb: (f64, f64),
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    Some(met((a, (ua, va)), (b, (ub, vb)), tolerance))
}

fn torus_residual(p: &Point3) -> f64 {
    let rho = (p.x * p.x + p.y * p.y).sqrt();
    (((rho - 2.0) * (rho - 2.0) + p.z * p.z).sqrt() - 0.5).abs()
}

/// The loops of the plane `x = 1.5 + offset` (the inner equator of a
/// torus (2, 0.5) lies at x = 1.5) against the torus.
fn sections(offset: f64) -> Vec<crate::geometry::curve_on_surface::CurveOnSurface> {
    let torus = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 2.0,
        minor_radius: 0.5,
    };
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(1.5 + offset, 0.0, 0.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
        u_axis: Vec3::new(0.0, 1.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let tol = Tolerance::default();
    let out = try_plane_torus(
        &plane,
        (-6.0, 6.0),
        (-6.0, 6.0),
        &torus,
        (0.0, TAU),
        (0.0, TAU),
        &tol,
    )
    .expect("claimed");
    out.into_iter()
        .filter_map(|ix| match ix {
            SurfaceSurfaceIntersection::Curve(c) => Some(*c),
            SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
        })
        .collect()
}

/// Failed before the crossing was spelled: opened outward (a waist) the
/// plane cut one loop, opened inward (a gap) two ovals passing beside
/// the point, neither through it.
#[test]
fn a_plane_opened_from_a_saddle_tangency_within_the_tolerance_crosses_at_it() {
    let linear = Tolerance::default().linear();
    for k in [0.5, -0.5] {
        let offset = k * linear;
        let curves = sections(offset);
        assert_eq!(
            curves.len(),
            2,
            "offset {k}: two loops meeting at the crossing"
        );
        let crossing = Point3::new(1.5 + 0.5 * offset, 0.0, 0.0);
        for c in &curves {
            let t = c.curve_3d.closest_point(&crossing).expect("a foot");
            let gap = c.curve_3d.point_at(t).distance_to(&crossing);
            assert!(
                gap < 0.1 * linear,
                "offset {k}: a loop passes the crossing {gap:.3e} away"
            );
            for i in 0..=512 {
                let p = c.curve_3d.point_at(i as f64 / 512.0);
                assert!(
                    torus_residual(&p) <= 0.5 * linear,
                    "offset {k}: off the torus"
                );
                assert!(
                    (p.x - 1.5 - offset).abs() <= 0.5 * linear,
                    "offset {k}: off the plane"
                );
            }
        }
    }
}

/// Opened past the tolerance the plane keeps its exact section: one loop
/// with a waist outward, two ovals inward.
#[test]
fn a_plane_opened_past_the_tolerance_keeps_its_exact_section() {
    let linear = Tolerance::default().linear();
    assert_eq!(sections(3.0 * linear).len(), 1);
    assert_eq!(sections(-3.0 * linear).len(), 2);
    for c in sections(3.0 * linear)
        .iter()
        .chain(sections(-3.0 * linear).iter())
    {
        let crossing = Point3::new(1.5, 0.0, 0.0);
        let t = c.curve_3d.closest_point(&crossing).expect("a foot");
        assert!(c.curve_3d.point_at(t).distance_to(&crossing) > 10.0 * linear);
    }
}

/// A plane tangent across the tube, cutting every tube circle, meets itself
/// at one crossing with nothing else to turn at: each side of the tube is a
/// loop of its own, its corner at its closure. Recorded failing state: one
/// loop, its middle's corner rounded off 29 tolerances from the crossing, so
/// the two passes met nowhere (PT-V 10111191).
#[test]
fn both_passes_of_a_section_with_one_crossing_run_through_it() {
    let (major, minor) = (1.2e-3, 0.4e-3);
    let torus = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: major,
        minor_radius: minor,
    };
    let linear = Tolerance::default().linear();
    for (lean, k) in [(1.0_f64, -0.5), (1.0, 0.5), (0.7, -0.5), (0.4, -0.3)] {
        // Tangent on the tube's inner side, `lean` from the axis plane.
        let (s, c) = lean.sin_cos();
        let normal = Vec3::new(-c, 0.0, s);
        let touch = Point3::new(major - minor * c, 0.0, minor * s);
        let wide = (-1e-2, 1e-2);
        let plane = SurfaceGeometry::Plane {
            origin: touch + normal * (k * linear),
            normal,
            u_axis: Vec3::new(0.0, 1.0, 0.0),
            v_axis: Vec3::new(s, 0.0, c),
        };
        let tol = Tolerance::default();
        let round = (0.0, TAU);
        let found = try_plane_torus(&plane, wide, wide, &torus, round, round, &tol).expect("met");
        let crossing = touch + normal * (0.5 * k * linear);
        let passes: usize = found
            .iter()
            .filter_map(|ix| match ix {
                SurfaceSurfaceIntersection::Curve(c) => Some(&c.curve_3d),
                SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
            })
            .map(|c| {
                let (a, b) = c.parameter_range();
                let ends = [c.point_at(a), c.point_at(b)];
                assert!(ends.iter().all(|p| p.distance_to(&crossing) < 0.1 * linear));
                // Every other time it comes near, counted by its halves.
                let mid = c.point_at(0.5 * (a + b));
                assert!(mid.distance_to(&crossing) > 100.0 * linear);
                1
            })
            .sum();
        assert_eq!(passes, 2, "lean {lean}, opened {k}");
    }
}

/// The lens a plane cuts a few tens of tolerances into a ring a kilometre
/// across is one loop, its ends one point. Recorded failing state: microns
/// apart, the ends read back through `acos` of a ratio a rounding short of
/// one (PT-I 473).
#[test]
fn a_shallow_lens_on_a_large_ring_closes_on_itself() {
    let torus = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 1300.0,
        minor_radius: 400.0,
    };
    let linear = Tolerance::default().linear();
    for lean in [0.3_f64, 0.7, 1.1] {
        let (s, c) = lean.sin_cos();
        let normal = Vec3::new(c * 0.8, c * 0.6, s);
        let out = 1300.0 + 400.0 * c;
        let touch = Point3::new(0.8 * out, 0.6 * out, 400.0 * s);
        let wide = (-3e3, 3e3);
        let plane = SurfaceGeometry::Plane {
            origin: touch - normal * (50.0 * linear),
            normal,
            u_axis: Vec3::new(-0.6, 0.8, 0.0),
            v_axis: Vec3::new(-0.8 * s, -0.6 * s, c),
        };
        let tol = Tolerance::default();
        let round = (0.0, TAU);
        let found = try_plane_torus(&plane, wide, wide, &torus, round, round, &tol).expect("met");
        let [SurfaceSurfaceIntersection::Curve(lens)] = found.as_slice() else {
            panic!("one lens, not {}", found.len());
        };
        let (a, b) = lens.curve_3d.parameter_range();
        let gap = lens
            .curve_3d
            .point_at(a)
            .distance_to(&lens.curve_3d.point_at(b));
        assert!(gap < 0.1 * linear, "lean {lean}: ends {gap:e} apart");
    }
}
