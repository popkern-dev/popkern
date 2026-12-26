// Structural lint marker: this file is test code, included via #[path] under #[cfg(test)].
#[cfg(test)]
use super::*;
use popkern_core::{geometry::Vec3, topology::BRep};

// -- ray_intersects_aabb

#[test]
fn ray_through_aabb_center_hits() {
    let aabb =
        Aabb::from_points(&[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)]).expect("aabb");
    let origin = Point3::new(-1.0, 0.5, 0.5);
    let dir = Vec3::new(1.0, 0.0, 0.0);
    assert!(ray_intersects_aabb(&origin, &dir, &aabb));
}

#[test]
fn ray_missing_aabb_returns_false() {
    let aabb =
        Aabb::from_points(&[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)]).expect("aabb");
    let origin = Point3::new(-1.0, 5.0, 0.5);
    let dir = Vec3::new(1.0, 0.0, 0.0);
    assert!(!ray_intersects_aabb(&origin, &dir, &aabb));
}

#[test]
fn ray_behind_aabb_returns_false() {
    let aabb =
        Aabb::from_points(&[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)]).expect("aabb");
    // Origin beyond the box, ray pointing away.
    let origin = Point3::new(2.0, 0.5, 0.5);
    let dir = Vec3::new(1.0, 0.0, 0.0);
    assert!(!ray_intersects_aabb(&origin, &dir, &aabb));
}

#[test]
fn ray_from_inside_aabb_hits() {
    let aabb =
        Aabb::from_points(&[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)]).expect("aabb");
    let origin = Point3::new(0.5, 0.5, 0.5);
    let dir = Vec3::new(1.0, 0.0, 0.0);
    assert!(ray_intersects_aabb(&origin, &dir, &aabb));
}

#[test]
fn ray_parallel_to_slab_outside_misses() {
    let aabb =
        Aabb::from_points(&[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)]).expect("aabb");
    // Origin outside y-slab, direction has zero y component.
    let origin = Point3::new(0.5, 2.0, 0.5);
    let dir = Vec3::new(1.0, 0.0, 0.0);
    assert!(!ray_intersects_aabb(&origin, &dir, &aabb));
}

// -- point_in_solid

fn unit_cube_with_aabbs() -> (BRep, Vec<(FaceHandle, Aabb)>) {
    let cube = BRep::unit_cube().expect("unit cube");
    let aabbs = crate::intersect::compute_face_aabbs(&cube);
    (cube, aabbs)
}

#[test]
fn point_inside_unit_cube() {
    let (cube, aabbs) = unit_cube_with_aabbs();
    let pt = Point3::new(0.5, 0.5, 0.5);
    let result = point_in_solid(&pt, &cube, &aabbs)
        .known()
        .expect("classification should succeed");
    assert_eq!(result, PointClassification::Inside);
}

#[test]
fn point_outside_unit_cube() {
    let (cube, aabbs) = unit_cube_with_aabbs();
    let pt = Point3::new(2.0, 0.0, 0.0);
    let result = point_in_solid(&pt, &cube, &aabbs)
        .known()
        .expect("classification should succeed");
    assert_eq!(result, PointClassification::Outside);
}

#[test]
fn point_far_outside_unit_cube() {
    let (cube, aabbs) = unit_cube_with_aabbs();
    let pt = Point3::new(100.0, 100.0, 100.0);
    let result = point_in_solid(&pt, &cube, &aabbs)
        .known()
        .expect("classification should succeed");
    assert_eq!(result, PointClassification::Outside);
}

#[test]
fn point_negative_outside_unit_cube() {
    let (cube, aabbs) = unit_cube_with_aabbs();
    let pt = Point3::new(-1.0, -1.0, -1.0);
    let result = point_in_solid(&pt, &cube, &aabbs)
        .known()
        .expect("classification should succeed");
    assert_eq!(result, PointClassification::Outside);
}

// -- pick_sample_point

#[test]
fn pick_sample_point_on_cube_face_is_inside_bbox() {
    let cube = BRep::unit_cube().expect("cube");
    for fh in cube.faces.keys() {
        let pt = pick_sample_point(&cube, fh);
        assert!(pt.x >= -0.1 && pt.x <= 1.1, "x out of range: {}", pt.x);
        assert!(pt.y >= -0.1 && pt.y <= 1.1, "y out of range: {}", pt.y);
        assert!(pt.z >= -0.1 && pt.z <= 1.1, "z out of range: {}", pt.z);
    }
}

// -- face_parameter_range

#[test]
fn face_parameter_range_is_finite_for_cube() {
    let cube = BRep::unit_cube().expect("cube");
    for fh in cube.faces.keys() {
        let ((u_min, u_max), (v_min, v_max)) = face_parameter_range(&cube, fh);
        assert!(u_min.is_finite(), "u_min not finite");
        assert!(u_max.is_finite(), "u_max not finite");
        assert!(v_min.is_finite(), "v_min not finite");
        assert!(v_max.is_finite(), "v_max not finite");
        assert!(u_min < u_max, "u_min >= u_max");
        assert!(v_min < v_max, "v_min >= v_max");
    }
}

#[test]
fn face_parameter_range_face_with_no_surface_returns_default() {
    use popkern_core::topology::{Face, HalfEdgeHandle, Loop};
    let mut brep = BRep::new();
    // Create a face with no surface.
    let loop_h = brep.loops.insert(Loop {
        half_edge: HalfEdgeHandle::default(),
        face: popkern_core::topology::FaceHandle::default(),
        vertex: None,
    });
    let face_h = brep.faces.insert(Face {
        outer_loop: loop_h,
        inner_loops: Vec::new(),
        back: popkern_core::topology::ShellHandle::default(),
        front: popkern_core::topology::ShellHandle::default(),
        surface: None,
        name: None,
        tolerance: None,
        role: Default::default(),
    });
    brep.loops[loop_h].face = face_h;
    let ((u_min, u_max), (v_min, v_max)) = face_parameter_range(&brep, face_h);
    // Should return the fallback (-10, 10) x (-10, 10).
    assert_eq!(u_min, -10.0);
    assert_eq!(u_max, 10.0);
    assert_eq!(v_min, -10.0);
    assert_eq!(v_max, 10.0);
}

// Edge-case / fallback tests live in classify_edge_tests.rs.

/// A whole ball's sample lies on it. Recorded failing state: its vertices are
/// its poles, and their centroid, its centre, was the sample.
#[test]
fn the_sample_of_a_whole_ball_lies_on_it() {
    let ball = BRep::sphere(2.0).expect("sphere");
    let face = ball.faces.keys().next().expect("a face");
    let p = pick_sample_point(&ball, face);
    let r = p.distance_to(&Point3::new(0.0, 0.0, 0.0));
    assert!((r - 2.0).abs() < 1e-12, "{p:?}");
}
