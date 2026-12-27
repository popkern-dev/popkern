#[cfg(test)]
use super::marching_helpers::wrap_parameter;
use super::marching_newton::march_project;
use super::*;
use crate::geometry::Point3;
use crate::geometry::Vec3;
use crate::geometry::intersection::degeneracy::{
    DefaultDegeneracyHandler, RobustDegeneracyHandler,
};
use crate::geometry::intersection::surface_surface::intersect_surfaces_with_handler;
use std::f64::consts::{PI, TAU};

fn xy_plane() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

fn xz_plane() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 1.0, 0.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    }
}

fn z5_plane() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 5.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// The solver finds the intersection of the XY plane (z=0) and the XZ
/// plane (y=0), which is the X axis.  The advancing-front constraint
/// `(p - target) · X = 0` fixes x along the march, pinning the solution
/// to the unique point on the X axis with x=0.5, y=0, z=0.
#[test]
fn project_onto_two_perpendicular_planes() {
    let s1 = xy_plane(); // z = 0
    let s2 = xz_plane(); // y = 0

    // Use march_dir = X so the front constraint has non-zero Jacobian entries
    // for the XY plane (whose partials are in the XY plane).
    let march_dir = Vec3::new(1.0, 0.0, 0.0);
    let target = Point3::new(0.5, 0.0, 0.0);

    let result = march_project(
        &s1,
        0.1,
        0.1,
        &s2,
        0.1,
        0.4,
        &target,
        &march_dir,
        &Tolerance::default(),
    );

    assert!(result.is_some(), "expected convergence");
    let s = result.unwrap();
    assert!(s.point.y.abs() < 1e-8, "point should lie on XZ plane (y=0)");
    assert!(s.point.z.abs() < 1e-8, "point should lie on XY plane (z=0)");
}

/// Two parallel planes (z=0 and z=5) never intersect; the Jacobian for
/// the surface-difference rows is singular.
#[test]
fn fails_for_parallel_planes() {
    let s1 = xy_plane(); // z = 0
    let s2 = z5_plane(); // z = 5

    let result = march_project(
        &s1,
        0.0,
        0.0,
        &s2,
        0.0,
        0.0,
        &Point3::new(0.0, 0.0, 2.5),
        &Vec3::new(1.0, 0.0, 0.0),
        &Tolerance::default(),
    );

    assert!(result.is_none(), "parallel planes should not converge");
}

/// Two perpendicular planes (z=0 normal and x=0 normal) intersect along the
/// y-axis.  Marching from the origin should produce samples along y with
/// x ~ 0 and z ~ 0.
#[test]
fn march_two_perpendicular_planes() {
    let s1 = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let s2 = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
        u_axis: Vec3::new(0.0, 1.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let start = MarchSample {
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
        point: Point3::new(0.0, 0.0, 0.0),
    };
    let (samples, is_closed) = march(
        &s1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &s2,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &start,
        &Tolerance::default(),
        &DefaultDegeneracyHandler,
    );
    assert!(samples.len() > 2, "Should produce multiple samples");
    assert!(!is_closed, "Planes produce open intersection");
    // All samples should have x ~ 0 and z ~ 0 (intersection is y-axis)
    for s in &samples {
        assert!(
            (s.point.x).abs() < 1e-4,
            "x should be ~0, got {}",
            s.point.x
        );
        assert!(
            (s.point.z).abs() < 1e-4,
            "z should be ~0, got {}",
            s.point.z
        );
    }
}

/// `wrap_parameter` should fold values outside the range back in for
/// periodic parameters, and leave non-periodic values unchanged.
#[test]
fn wrap_parameter_basic() {
    // Just past the top of [0, TAU]: wraps back near the bottom.
    let wrapped_high = wrap_parameter(6.5, (0.0, TAU), Some(TAU));
    assert!(
        (wrapped_high - (6.5 - TAU)).abs() < 1e-10,
        "expected {}, got {}",
        6.5 - TAU,
        wrapped_high
    );

    // Just below 0 on [0, TAU]: wraps to near TAU.
    let wrapped_low = wrap_parameter(-0.5, (0.0, TAU), Some(TAU));
    assert!(
        (wrapped_low - (TAU - 0.5)).abs() < 1e-10,
        "expected {}, got {}",
        TAU - 0.5,
        wrapped_low
    );

    // Non-periodic: value is returned unchanged.
    assert_eq!(
        wrap_parameter(6.5, (0.0, TAU), None),
        6.5,
        "non-periodic value should be unchanged"
    );
}

/// The intersection of a unit cylinder (u periodic, [0, TAU]) and a
/// horizontal plane at z=0.5 is a closed circle.  Marching should wrap
/// around the seam at u=0/2π and detect the closed curve.
///
/// We supply the starting point directly to avoid the expensive
/// `find_starting_points` subdivision and keep the test fast.
#[test]
fn march_crosses_cylinder_seam() {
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
    // At u1=0, v1=0.5 the cylinder gives point (1, 0, 0.5).
    // On the plane at z=0.5, (1, 0, 0.5) maps to u2=1, v2=0.
    let start = MarchSample {
        u1: 0.0,
        v1: 0.5,
        u2: 1.0,
        v2: 0.0,
        point: Point3::new(1.0, 0.0, 0.5),
    };
    let tol = Tolerance::default().with_linear(1e-3);
    let (samples, is_closed) = march(
        &cylinder,
        (0.0, TAU),
        (0.0, 1.0),
        &plane,
        (-2.0, 2.0),
        (-2.0, 2.0),
        &start,
        &tol,
        &DefaultDegeneracyHandler,
    );
    assert!(
        samples.len() > 3,
        "should produce multiple samples, got {}",
        samples.len()
    );
    assert!(
        is_closed,
        "cylinder-plane intersection should be a closed curve"
    );
    // All samples should be at z ~ 0.5 (on the plane) and radius ~ 1.0 (on the cylinder).
    for s in &samples {
        assert!(
            (s.point.z - 0.5).abs() < 1e-2,
            "z should be ~0.5, got {}",
            s.point.z
        );
        let r = (s.point.x * s.point.x + s.point.y * s.point.y).sqrt();
        assert!((r - 1.0).abs() < 1e-2, "radius should be ~1.0, got {}", r);
    }
}

/// `estimate_normal_near_singularity` should recover a usable outward-pointing
/// normal near the north pole of a sphere, where the exact normal is degenerate.
#[test]
fn estimate_normal_at_sphere_pole() {
    let sphere = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: crate::geometry::Vec3::Z,
    };
    // At v=0 (north pole) the exact normal is degenerate; sample slightly off-pole.
    let n = super::marching_helpers::estimate_normal_near_singularity(&sphere, 0.0, 0.01, 0.1);
    assert!(n.is_some(), "should recover a normal near the pole");
    // Near the north pole (v=0), the sphere normal (partial_u × partial_v) points inward
    // (−z for the unit sphere at the north pole). We only require that the z component is
    // large in magnitude, confirming the estimate is oriented along the pole axis.
    assert!(
        n.unwrap().z.abs() > 0.5,
        "estimated normal should be oriented along the pole axis (large |z| component near north pole)"
    );
}

/// The intersection of a sphere and a plane that cuts near the pole should be
/// found by the robust marching path, which can handle the degenerate normal
/// at the pole singularity.
#[test]
fn sphere_plane_through_pole() {
    let sphere = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: crate::geometry::Vec3::Z,
    };
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.5, 0.0, 0.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
        u_axis: Vec3::new(0.0, 1.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    };
    // Plane at x=0.5 intersects sphere — curve passes near poles.
    let result = intersect_surfaces_with_handler(
        &sphere,
        (0.0, TAU),
        (0.0, PI),
        &plane,
        (-2.0, 2.0),
        (-2.0, 2.0),
        &Tolerance::default().with_linear(1e-3),
        &RobustDegeneracyHandler,
    );
    assert!(result.is_ok(), "intersection should not error");
    assert!(
        !result.unwrap().intersections.is_empty(),
        "should find intersection near pole"
    );
}

/// Two unit spheres that are externally tangent — touching at exactly one point
/// `(1, 0, 0)`.  The contact point has perfectly parallel (anti-parallel) normals,
/// so `N1 × N2 = 0`.
///
/// The `DefaultDegeneracyHandler` stops at the tangent starting point and routes
/// through coincident-region detection, which finds no coincident region and
/// returns an empty result.  The important property is that the call returns
/// `Ok` without panicking.
///
/// With `RobustDegeneracyHandler` the tangent starting point is not skipped;
/// the perturbation-based direction finder is invoked.  Again the call must
/// return `Ok` — whether or not a curve is found depends on the geometry, but
/// we must not crash.
#[test]
fn tangent_spheres_detected() {
    use crate::geometry::intersection::surface_surface::intersect_surfaces;
    let s1 = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: crate::geometry::Vec3::Z,
    };
    let s2 = SurfaceGeometry::Sphere {
        center: Point3::new(2.0, 0.0, 0.0),
        radius: 1.0,
        axis: crate::geometry::Vec3::Z,
    };
    let tol = Tolerance::default().with_linear(1e-3);

    // Default handler: should not panic and should return Ok.
    let result_default =
        intersect_surfaces(&s1, (0.0, TAU), (0.0, PI), &s2, (0.0, TAU), (0.0, PI), &tol);
    assert!(
        result_default.is_ok(),
        "tangent spheres (default handler) should return Ok, got {:?}",
        result_default.err()
    );

    // Robust handler: must also return Ok without panicking.
    let result_robust = intersect_surfaces_with_handler(
        &s1,
        (0.0, TAU),
        (0.0, PI),
        &s2,
        (0.0, TAU),
        (0.0, PI),
        &tol,
        &RobustDegeneracyHandler,
    );
    assert!(
        result_robust.is_ok(),
        "tangent spheres (robust handler) should return Ok, got {:?}",
        result_robust.err()
    );
}

/// Test the `tangent_basis` helper: the two returned vectors should be
/// perpendicular to the normal and to each other.
#[test]
fn tangent_basis_orthogonality() {
    let normals = [
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 1.0, 1.0),
    ];
    for normal in &normals {
        let (tu, tv) = super::marching_helpers::tangent_basis(normal);
        let n = normal.normalized().unwrap();
        assert!(
            n.dot(&tu).abs() < 1e-10,
            "tu should be perpendicular to normal, dot={} for normal={:?}",
            n.dot(&tu),
            normal
        );
        assert!(
            n.dot(&tv).abs() < 1e-10,
            "tv should be perpendicular to normal, dot={} for normal={:?}",
            n.dot(&tv),
            normal
        );
        assert!(
            tu.dot(&tv).abs() < 1e-10,
            "tu and tv should be perpendicular to each other, dot={} for normal={:?}",
            tu.dot(&tv),
            normal
        );
    }
}

/// Test `find_tangent_march_direction`: on a unit sphere at the equator and a
/// parallel plane, the perturbation direction should be non-zero and normalised.
#[test]
fn find_tangent_march_direction_returns_unit_vec() {
    // Sphere at origin, radius 1.  At (u=0, v=PI/2) the point is (1, 0, 0).
    let sphere = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: crate::geometry::Vec3::Z,
    };
    // Plane with normal (1, 0, 0) — tangent to the sphere at (1, 0, 0).
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(1.0, 0.0, 0.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
        u_axis: Vec3::new(0.0, 1.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let point = Point3::new(1.0, 0.0, 0.0);
    let tol = Tolerance::default().with_linear(1e-3);

    let dir = super::marching_helpers::find_tangent_march_direction(
        &sphere,
        0.0,
        PI / 2.0,
        &plane,
        0.0,
        0.0,
        &point,
        &tol,
    );
    assert!(
        dir.is_some(),
        "should find a tangent march direction for sphere-plane tangency"
    );
    let d = dir.unwrap();
    let len = d.length();
    assert!(
        (len - 1.0).abs() < 1e-10,
        "direction should be a unit vector, got length {}",
        len
    );
}

// ---------------------------------------------------------------------------
// Helper: fully-degenerate NURBS surface (all control points at the same spot).
// Its normal_at is zero everywhere — useful for singularity-path testing.
// ---------------------------------------------------------------------------
#[allow(dead_code)]
fn degenerate_nurbs_surface(origin: Point3) -> SurfaceGeometry {
    use crate::geometry::nurbs_surface::NurbsSurface;
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        // All four control points at the same location ⇒ partial_u = partial_v = 0.
        control_points: vec![origin, origin, origin, origin],
        num_u: 2,
        num_v: 2,
        weights: vec![1.0, 1.0, 1.0, 1.0],
    })
}

/// PK-572: a sub-period window wraps only by the TRUE period, to the
/// representative nearest the window, and the march exits there. The
/// former span-modulus wrap moved a sample just below a fillet
/// torus's azimuth window (1.11977, 2.02182) to just below its top
/// edge — a different surface point — and the march oscillated for
/// 200k steps.
#[test]
fn sub_period_window_wraps_by_true_period_and_exits() {
    let w = (1.119_769_514_852_807, 2.021_823_138_736_986_3);
    let just_below = w.0 - 1e-5;
    assert!((wrap_parameter(just_below, w, Some(TAU)) - just_below).abs() < 1e-12);
    assert!(exits_window(just_below, w, Some(TAU)));
    // A full lap away is the same surface point: folds to the nearer edge.
    let lapped = wrap_parameter(just_below + 2.0 * TAU, w, Some(TAU));
    assert!((lapped - just_below).abs() < 1e-12, "lapped {lapped}");
    let just_above = w.1 + 1e-5;
    assert!((wrap_parameter(just_above - TAU, w, Some(TAU)) - just_above).abs() < 1e-12);
    assert!(exits_window(just_above, w, Some(TAU)));
    // Inside stays put and does not exit.
    assert_eq!(wrap_parameter(1.5, w, Some(TAU)), 1.5);
    assert!(!exits_window(1.5, w, Some(TAU)));
    // A full-period window (a few ULPs short) never exits.
    let full = (0.0, TAU * (1.0 - 1e-15));
    assert!(!exits_window(TAU + 0.1, full, Some(TAU)));
    assert!((wrap_parameter(TAU + 0.1, full, Some(TAU)) - 0.1).abs() < 1e-12);
    // Non-periodic axes exit on either side.
    assert!(exits_window(-0.1, (0.0, 1.0), None));
    assert!(!exits_window(0.5, (0.0, 1.0), None));
}

/// `wrap_parameter` should return the input unchanged when `period <= 0`.
///
/// This exercises the early-return guard `if period <= 0.0` (the zero-period
/// branch that is distinct from the non-periodic early-return).
#[test]
fn wrap_parameter_zero_period() {
    // Degenerate range where start == end → period = 0.
    let result = wrap_parameter(3.0, (2.0, 2.0), Some(TAU));
    assert_eq!(
        result, 3.0,
        "zero-period periodic parameter should be returned unchanged"
    );

    // Inverted range → period < 0.
    let result_neg = wrap_parameter(3.0, (5.0, 2.0), Some(TAU));
    assert_eq!(
        result_neg, 3.0,
        "negative-period range should be returned unchanged"
    );
}
