//! PK-1153: a ball beside a box's top edge, the plane x sphere circle
//! tangent to that edge from outside, is no crossing; sunk into the
//! edge it is.

use crate::error::ValidationError;
use crate::geometry::Transform3;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

/// A unit cube and a ball of radius 0.4 beside its edge x = z = 1,
/// `clear` from it along the edge's outward bisector, in one body of
/// two shells, scaled by `scale`.
fn cube_and_ball_beside_edge(clear: f64, scale: f64) -> BRep {
    let r = 0.4;
    let d = (r + clear / scale) / std::f64::consts::SQRT_2;
    let mut body = BRep::unit_cube().expect("cube");
    let ball = BRep::sphere(r)
        .expect("sphere")
        .transform(&Transform3::translation(1.0 + d, 0.5, 1.0 + d))
        .expect("moves");
    body.append_body(&ball);
    body.transform(&Transform3::scale_uniform(scale))
        .expect("scales")
}

#[test]
fn a_circle_touching_a_face_edge_from_outside_is_no_crossing() {
    for scale in [1.0, 1.0e-3, 290.0] {
        let body = cube_and_ball_beside_edge(2.0e-6, scale);
        assert!(
            body.validate_self_intersection().is_ok(),
            "scale {scale}: {:?}",
            body.validate_self_intersection()
        );
    }
}

#[test]
fn a_ball_sunk_into_the_edge_still_crosses() {
    for scale in [1.0, 1.0e-3, 290.0] {
        let body = cube_and_ball_beside_edge(-1.0e-2 * scale, scale);
        assert!(
            matches!(
                body.validate_self_intersection(),
                Err(ValidationError::SelfIntersection { .. })
            ),
            "scale {scale}"
        );
    }
}

/// A point on a face's edge is near the face's boundary at any scale, and
/// one three tolerances off it is not.
#[test]
fn a_point_on_an_edge_is_near_the_boundary_at_every_scale() {
    use crate::geometry::Point3;
    let reach = Tolerance::default().linear_reach();
    for scale in [1e-3, 1.0, 100.0, 490.0] {
        let cube = BRep::unit_cube()
            .expect("cube")
            .transform(&Transform3::scale_uniform(scale))
            .expect("scales");
        let top = cube
            .faces
            .keys()
            .find(|&f| {
                cube.face_outer_loop_positions(f)
                    .iter()
                    .all(|p| (p.z - scale).abs() < 1e-9)
            })
            .expect("a top face");
        for k in 1..40 {
            let on = f64::from(k) / 40.0 * scale * 0.9973;
            let at = |off: f64| Point3::new(on, off, scale);
            assert!(
                cube.point_near_face_boundary(top, &at(0.0), reach),
                "scale {scale}: a point on the edge at {on}"
            );
            assert!(
                !cube.point_near_face_boundary(top, &at(3e-6), reach),
                "scale {scale}: three tolerances in at {on}"
            );
        }
    }
}

/// Read inside a face, a point under the resolution from its edge is on the
/// edge, and one three resolutions in stays inside.
#[test]
fn inside_by_less_than_the_resolution_is_on_the_edge() {
    use super::TrimContainment::{Boundary, Interior};
    use crate::geometry::Point3;
    let linear = Tolerance::default().linear();
    let cube = BRep::unit_cube().expect("cube");
    let top = cube
        .faces
        .keys()
        .find(|&f| {
            let corners = cube.face_outer_loop_positions(f);
            corners.iter().all(|p| (p.z - 1.0).abs() < 1e-9)
        })
        .expect("a top face");
    let read = |inside: f64| {
        let at = Point3::new(0.4, inside * linear, 1.0);
        cube.on_boundary_in_space(top, &at, Some(Interior), linear)
    };
    assert_eq!(read(0.6), Some(Boundary));
    assert_eq!(read(3.0), Some(Interior));
}

/// Asked by a point of the crossing alone, as the free-form readers know it:
/// the top's plane and the ball meet in a circle that touches the top's edge
/// from outside, or goes in over it. Recorded failing state: there was no such
/// question, and one sample on an edge and inside the other face was a
/// crossing (corpus CW-V 11140, WW-E 10049).
#[test]
fn a_crossing_known_by_a_point_tells_a_touch_from_an_entry() {
    use crate::geometry::Point3;
    use crate::geometry::surface::SurfaceGeometry;
    let linear = Tolerance::default().linear();
    let cube = BRep::unit_cube().expect("cube");
    let on_top = |p: &Point3| (p.z - 1.0).abs() < 1e-12;
    let top = cube
        .faces
        .keys()
        .find(|&f| cube.face_outer_loop_positions(f).iter().all(on_top))
        .expect("a top");
    // A circle of radius 0.3 in the top's plane, its nearest point `beyond`
    // the edge x = 1.
    let touches = |beyond: f64, at: Point3| {
        let ball = SurfaceGeometry::Sphere {
            center: Point3::new(1.0 + 0.3 + beyond, 0.5, 1.4),
            radius: 0.5,
            axis: crate::geometry::Vec3::new(0.0, 0.0, 1.0),
        };
        let plane = &cube.faces[top].surface.as_ref().expect("a plane").geometry;
        cube.meets_boundary_from_outside((top, plane), &ball, &at, linear)
    };
    let edge = Point3::new(1.0, 0.5, 1.0);
    assert!(touches(0.0, edge), "tangent to the edge");
    assert!(touches(-0.3 * linear, edge), "a third of a resolution in");
    assert!(!touches(
        -1.0e-3,
        Point3::new(1.0, 0.5 + 0.024_474_476, 1.0)
    ));
}
