use super::*;

const X: Vec3 = Vec3 {
    x: 1.0,
    y: 0.0,
    z: 0.0,
};
const Z: Vec3 = Vec3 {
    x: 0.0,
    y: 0.0,
    z: 1.0,
};
const O: Point3 = Point3 {
    x: 0.0,
    y: 0.0,
    z: 0.0,
};

/// Every simple surface answers, a ball and a ring among them.
#[test]
fn every_simple_surface_says_how_far_off_a_point_is() {
    let ball = SurfaceGeometry::Sphere {
        center: O,
        radius: 2.0,
        axis: X,
    };
    let ring = SurfaceGeometry::Torus {
        center: O,
        axis: Z,
        major_radius: 3.0,
        minor_radius: 1.0,
    };
    let round = SurfaceGeometry::Cylinder {
        origin: O,
        axis: Z,
        radius: 2.0,
    };
    let flat = SurfaceGeometry::Plane {
        origin: O,
        normal: Z,
        u_axis: X,
        v_axis: Z.cross(&X),
    };
    let cone = SurfaceGeometry::Cone {
        apex: O,
        axis: Z,
        half_angle: std::f64::consts::FRAC_PI_4,
    };
    for (surface, on, off) in [
        (
            &ball,
            Point3::new(0.0, 0.0, 2.0),
            Point3::new(0.0, 0.0, 2.5),
        ),
        (
            &ring,
            Point3::new(3.0, 0.0, 1.0),
            Point3::new(3.0, 0.0, 1.5),
        ),
        (
            &round,
            Point3::new(0.0, 2.0, 9.0),
            Point3::new(0.0, 2.5, 9.0),
        ),
        (
            &flat,
            Point3::new(5.0, 2.0, 0.0),
            Point3::new(5.0, 2.0, 0.5),
        ),
        (
            &cone,
            Point3::new(0.0, 2.0, 2.0),
            Point3::new(0.0, 2.5, 2.0),
        ),
    ] {
        let read = |p: &Point3| off_simple_surface(surface, p).expect("a closed form");
        assert!(read(&on) < 1e-15, "{surface:?}");
        assert!((read(&off) - 0.5).abs() < 1e-15, "{surface:?}");
    }
}

/// The halves of one circle bend apart; a straight prior takes no side.
#[test]
fn the_other_half_of_a_ring_bends_the_other_way() {
    let half = |from: f64| CurveOnEdge {
        geometry: CurveGeometry::Arc {
            center: O,
            normal: Z,
            radius: 1.0,
            start_angle: from,
            end_angle: from + std::f64::consts::PI,
        },
        t_start: from,
        t_end: from + std::f64::consts::PI,
    };
    let (upper, lower) = (half(0.0), half(std::f64::consts::PI));
    let window = |c: &CurveOnEdge| (c.t_start, c.t_end);
    assert!(bends_the_other_way(&upper, &lower.geometry, window(&lower)));
    assert!(!bends_the_other_way(
        &upper,
        &upper.geometry,
        window(&upper)
    ));
    let chord = CurveOnEdge::line_segment(
        upper.geometry.point_at(upper.t_start),
        upper.geometry.point_at(upper.t_end),
        1e-9,
    )
    .expect("a chord");
    assert!(!bends_the_other_way(
        &chord,
        &lower.geometry,
        window(&lower)
    ));
}
