use super::*;

const T: Vec3 = Vec3 {
    x: 1.0,
    y: 0.0,
    z: 0.0,
};
const D: Vec3 = Vec3 {
    x: 0.0,
    y: 1.0,
    z: 0.0,
};

fn along(points: &[(f64, f64)]) -> Vec<Point3> {
    points
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect()
}

#[test]
fn an_edge_across_the_way_ends_it_and_one_beside_or_behind_does_not() {
    let at = (Point3::new(0.0, 0.0, 0.0), T);
    let across = along(&[(-1.0, 2.0), (1.0, 4.0)]);
    let hit = crosses_ray(across, at, D);
    assert!(hit.is_some_and(|h| (h - 3.0).abs() < 1e-12), "{hit:?}");
    assert_eq!(crosses_ray(along(&[(1.0, 0.0), (2.0, 4.0)]), at, D), None);
    assert_eq!(
        crosses_ray(along(&[(-1.0, -2.0), (1.0, -2.0)]), at, D),
        None
    );
}

/// An edge half a resolution off its face, probed over a way as short as a
/// thin lens: the angle is the face's, not the offset's.
#[test]
fn a_probe_is_read_from_the_faces_own_point() {
    let plane = crate::geometry::surface::SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: T,
        v_axis: D,
    };
    let f = RadialFrame {
        d: D,
        surface: &plane,
        uv: (0.0, 0.0),
    };
    let off = Point3::new(0.0, 0.0, 5.0e-9);
    let angle = probe_angle(&f, (off, T), 1.0e-6);
    assert!(angle.is_some_and(|a| a.abs() < 1.0e-9), "{angle:?}");
}
