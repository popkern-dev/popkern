use super::*;
use crate::geometry::Point3;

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

#[test]
fn find_starting_points_two_planes() {
    let s1 = xy_plane();
    let s2 = xz_plane();
    let points = find_starting_points(
        &s1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &s2,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &Tolerance::default(),
    );
    assert!(!points.is_empty(), "Should find starting points");
    assert!(
        !points[0].is_tangent,
        "XY/XZ intersection should be transversal"
    );
}

#[test]
fn no_starting_points_disjoint() {
    let s1 = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let s2 = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 10.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let points = find_starting_points(
        &s1,
        (0.0, 1.0),
        (0.0, 1.0),
        &s2,
        (0.0, 1.0),
        (0.0, 1.0),
        &Tolerance::default(),
    );
    assert!(
        points.is_empty(),
        "Disjoint parallel planes should yield no starting points"
    );
}

#[test]
fn tangent_classification() {
    // Two identical planes should produce tangent starting points (or not panic).
    let s = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    // For identical surfaces Newton may not converge (over-determined / under-constrained).
    // The key requirement is that this does not panic.
    let _ = find_starting_points(
        &s,
        (0.0, 1.0),
        (0.0, 1.0),
        &s,
        (0.0, 1.0),
        (0.0, 1.0),
        &Tolerance::default(),
    );
}

#[test]
fn classify_tangent_parallel_planes() {
    // Two parallel planes at the same height — normals are identical.
    let s = xy_plane();
    let sample = MarchSample {
        u1: 0.5,
        v1: 0.5,
        u2: 0.5,
        v2: 0.5,
        point: Point3::new(0.5, 0.5, 0.0),
    };
    let tol = Tolerance::default();
    assert!(
        classify_tangent(&s, &s, &sample, &tol),
        "Identical-normal planes should be classified tangent"
    );
}

#[test]
fn classify_transversal_perpendicular_planes() {
    let s1 = xy_plane();
    let s2 = xz_plane();
    let sample = MarchSample {
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
        point: Point3::new(0.0, 0.0, 0.0),
    };
    let tol = Tolerance::default();
    assert!(
        !classify_tangent(&s1, &s2, &sample, &tol),
        "Perpendicular planes should be classified transversal"
    );
}

#[test]
fn find_branch_points_does_not_panic() {
    // Basic smoke test: the function must return without panicking regardless of whether
    // any branches are found.
    let s1 = xy_plane();
    let s2 = xz_plane();
    let start = MarchSample {
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
        point: Point3::new(0.0, 0.0, 0.0),
    };
    let tol = Tolerance::default();
    let _ = find_branch_points(
        &s1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &s2,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &[],
        &start,
        &tol,
    );
}

#[test]
fn find_branch_points_excludes_existing_curve() {
    // Candidates that are on the existing traced curve must be filtered out.
    let s1 = xy_plane();
    let s2 = xz_plane();
    let start = MarchSample {
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
        point: Point3::new(0.0, 0.0, 0.0),
    };
    let tol = Tolerance::default();

    // Run once with no traced samples to collect candidates.
    let raw_branches = find_branch_points(
        &s1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &s2,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &[],
        &start,
        &tol,
    );

    // Now supply those same candidates as already-traced; result must be empty.
    let filtered = find_branch_points(
        &s1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &s2,
        (-1.0, 1.0),
        (-1.0, 1.0),
        &raw_branches,
        &start,
        &tol,
    );
    assert!(
        filtered.is_empty(),
        "All previously-found branches should be suppressed when supplied as traced_samples"
    );
}

#[test]
fn find_branch_points_no_branches_for_disjoint_surfaces() {
    // Disjoint parallel planes should produce no branch candidates.
    let s1 = xy_plane();
    let s2 = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 10.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let start = MarchSample {
        u1: 0.5,
        v1: 0.5,
        u2: 0.5,
        v2: 0.5,
        point: Point3::new(0.5, 0.5, 0.0),
    };
    let tol = Tolerance::default();
    let branches = find_branch_points(
        &s1,
        (0.0, 1.0),
        (0.0, 1.0),
        &s2,
        (0.0, 1.0),
        (0.0, 1.0),
        &[],
        &start,
        &tol,
    );
    // Newton projection should fail for disjoint surfaces, yielding no branches.
    assert!(
        branches.is_empty(),
        "Disjoint surfaces should yield no branch candidates"
    );
}

#[test]
fn queue_cap_prevents_oom_on_overlapping_surfaces() {
    use crate::geometry::nurbs_surface::NurbsSurface;
    let nurbs = SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ],
        num_u: 2,
        num_v: 2,
        weights: vec![1.0; 4],
    });
    let r = find_starting_points(
        &nurbs,
        (0.0, 1.0),
        (0.0, 1.0),
        &nurbs,
        (0.0, 1.0),
        (0.0, 1.0),
        &Tolerance::default(),
    );
    assert!(r.len() <= MAX_CANDIDATE_PAIRS);
}

/// Failed before the seeding cull read the surfaces' own boxes (scene
/// 1030): a cone 1e-2 into a cylinder of radius 0.8 crosses it in a
/// closed loop inside both windows, but both sampled nets lie inside
/// their surfaces (the cone's patch boxes began at x = 0.830, the cone
/// reaching 0.777), no patch pair overlapped and the pair met in no
/// curve.
#[test]
fn a_shallow_lens_inside_both_windows_is_seeded() {
    let cylinder = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, -1.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 0.8,
    };
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.8090271830290336, 2.1702023566317137, -1.9558880567501176),
        axis: Vec3::new(0.2950763923513458, -0.6930366293031296, 0.6577462680403983),
        half_angle: 0.30587887140485215,
    };
    let tolerance = Tolerance::default();
    let points = find_starting_points(
        &cylinder,
        (0.0, std::f64::consts::TAU),
        (-1.0, 3.0),
        &cone,
        (0.0, std::f64::consts::TAU),
        (0.9, 4.8),
        &tolerance,
    );
    let on_both = points.iter().filter(|sp| {
        let p = cylinder.point_at(sp.sample.u1, sp.sample.v1);
        let q = cone.point_at(sp.sample.u2, sp.sample.v2);
        p.distance_to(&q) <= 10.0 * tolerance.linear()
            && (p - Point3::new(0.8, 0.0, 0.118)).length() < 0.3
    });
    assert!(
        on_both.count() > 0,
        "no seed on the lens: {} seeds",
        points.len()
    );
}

/// A bicubic dome `size` across, its corners low and its middle
/// raised a fifth of its half-width, centred on the origin.
fn dome(size: f64) -> SurfaceGeometry {
    let half = 0.5 * size;
    let rise = [
        [0.0, 0.3, 0.3, 0.0],
        [0.3, 1.0, 1.0, 0.3],
        [0.3, 1.0, 1.0, 0.3],
        [0.0, 0.3, 0.3, 0.0],
    ];
    let mut control_points = Vec::new();
    for (i, row) in rise.iter().enumerate() {
        for (j, r) in row.iter().enumerate() {
            control_points.push(Point3::new(
                size * i as f64 / 3.0 - half,
                size * j as f64 / 3.0 - half,
                0.2 * half * r,
            ));
        }
    }
    SurfaceGeometry::Nurbs(crate::geometry::nurbs_surface::NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points,
        num_u: 4,
        num_v: 4,
        weights: vec![1.0; 16],
    })
}

/// The curves a sphere and the dome meet in: the sphere, centred over
/// the dome's middle, cuts its four corners off, one arc each.
fn sphere_cuts_dome_corners(size: f64) -> usize {
    let half = 0.5 * size;
    let sphere = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, -0.6 * half),
        radius: 1.35 * half,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = crate::geometry::intersection::intersect_surfaces(
        &sphere,
        (0.0, std::f64::consts::TAU),
        (0.0, std::f64::consts::PI),
        &dome(size),
        (0.0, 1.0),
        (0.0, 1.0),
        &Tolerance::default(),
    )
    .expect("the intersection");
    r.intersections.len()
}

/// The seeding Newton converges at any scale: its advancing direction
/// is the unit normals' cross product. Built from the chart normals'
/// cross product, whose length is the charts' speeds, the plane's
/// residual stayed near 1 at a thousand across though the point lay on
/// both surfaces and no seed converged (negative control: with the
/// direction unnormalized none of the four arcs is found at 2000
/// across).
#[test]
fn seeding_finds_the_same_arcs_at_any_scale() {
    for size in [2.0, 2000.0] {
        assert_eq!(sphere_cuts_dome_corners(size), 4, "size {size}");
    }
}
