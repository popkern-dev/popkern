//! A bounding box is what the body measures: closed forms for round bodies,
//! and the same for their free-form copies, whose control nets stand off.

use super::*;
use crate::geometry::Transform3;

fn near(name: &str, body: &BRep, want: ([f64; 3], [f64; 3])) {
    let held = body.bounding_box().expect("a box");
    let got = [held.min, held.max].map(|p| [p.x, p.y, p.z]);
    for (got, want) in got.iter().zip([want.0, want.1]) {
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-10, "{name}: {got:?} for {want:?}");
        }
    }
}

/// `body` with every surface and curve written as a spline.
fn free_form(mut body: BRep) -> BRep {
    for face in body.faces.keys().collect::<Vec<_>>() {
        body.edit_face_surface(face, |s| {
            let s = s.as_mut().expect("a surface");
            s.geometry = SurfaceGeometry::Nurbs(s.geometry.to_nurbs());
        });
    }
    body
}

#[test]
fn round_bodies_measure_past_their_vertices() {
    near("ball", &BRep::sphere(0.8).unwrap(), ([-0.8; 3], [0.8; 3]));
    near(
        "rod",
        &BRep::cylinder(2.0, 5.0).unwrap(),
        ([-2.0, -2.0, 0.0], [2.0, 2.0, 5.0]),
    );
}

#[test]
fn a_free_form_ball_measures_as_the_ball() {
    let ball = BRep::sphere(0.8).unwrap();
    let turned = Transform3::rotation_x(0.7).compose(&Transform3::rotation_y(0.4));
    for (t, stands_off) in [(Transform3::identity(), false), (turned, true)] {
        let copy = free_form(ball.clone()).transform(&t).unwrap();
        near("free-form ball", &copy, ([-0.8; 3], [0.8; 3]));
        let net = copy.extent_box().unwrap();
        assert_eq!(net.max.x > 0.8 + 1e-3, stands_off, "its net: {net:?}");
    }
}
