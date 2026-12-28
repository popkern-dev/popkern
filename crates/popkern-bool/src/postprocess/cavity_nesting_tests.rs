//! A cavity cut across two bodies is a hollow of their union.
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::topology::BRep;

use crate::{BoolOptions, SetExpr, nary_boolean};

fn ball(radius: f64, at: Point3) -> BRep {
    BRep::sphere(radius)
        .and_then(|b| b.transform(&Transform3::translation(at.x, at.y, at.z)))
        .expect("ball")
}

fn cube(side: f64, at: Point3) -> BRep {
    BRep::unit_cube()
        .and_then(|c| c.transform(&Transform3::scale_uniform(side)))
        .and_then(|c| c.transform(&Transform3::translation(at.x, at.y, at.z)))
        .expect("cube")
}

/// A ball centred on the face where a cube ends inside another body, cut
/// from their union: the hollow is two half balls, a region of its own,
/// not part of the outside. Recorded failing state: it was left there and
/// its volume added (eight three-body corpus
/// scenes, FS-X3 6032 the first).
#[test]
fn a_ball_cut_out_of_two_bodies_leaves_a_hollow() {
    let turn = Transform3::rotation_around_axis(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 2.0, 3.0).normalized().expect("axis"),
        0.7,
    )
    .expect("turn");
    let small = cube(1.0, Point3::new(0.0, 0.0, 0.0));
    let big = cube(2.0, Point3::new(-0.5, -0.5, 0.5));
    let tool = ball(0.3, Point3::new(0.0, 0.0, 0.0))
        .transform(&turn)
        .and_then(|b| b.transform(&Transform3::translation(0.5, 0.5, 1.0)))
        .expect("tool");
    let expr = SetExpr::body(0)
        .or(SetExpr::body(1))
        .minus(SetExpr::body(2));
    let cut = nary_boolean(&[&small, &big, &tool], &expr, &BoolOptions::default()).expect("cut");
    assert!(cut.validate_all().is_empty(), "{:?}", cut.validate_all());
    assert_eq!(cut.cavity_regions().len(), 1);
    assert_eq!(cut.solid_regions().len(), 1);
}

/// A ball of each radius about one point, every other one inside out, all
/// filed as if they bounded one solid.
fn nested(radii: &[f64]) -> BRep {
    let mut whole: Option<BRep> = None;
    for (k, &r) in radii.iter().enumerate() {
        let mut ball = BRep::sphere(r).expect("ball");
        if k % 2 == 1 {
            ball.reverse_body_orientation();
        }
        whole = Some(match whole {
            None => ball,
            Some(w) => crate::operation::helpers::combine_breps(w, ball).expect("side by side"),
        });
    }
    let mut body = whole.expect("balls");
    let first = body.solid_regions()[0];
    let faces: Vec<popkern_core::topology::FaceHandle> = body.faces.keys().collect();
    for &face in &faces[1..] {
        let sides = body.add_region_shell(first, face);
        body.set_face_sides(face, sides);
    }
    body
}

#[test]
fn a_lump_in_a_cavity_is_a_solid_of_its_own() {
    let mut body = nested(&[4.0, 3.0, 2.0, 1.0]);
    assert!(!body.validate_all().is_empty(), "filed under one solid");
    crate::sort_into_solids(&mut body).expect("sorted");
    assert_eq!(body.solid_regions().len(), 2);
    assert_eq!(body.cavity_regions().len(), 2);
    assert_eq!(body.body_kind(), popkern_core::topology::BodyKind::Solid);
    let found = body.validate_all();
    assert!(found.is_empty(), "{found:?}");
}

#[test]
fn one_piece_keeps_its_region() {
    let mut cube = BRep::unit_cube().expect("cube");
    let before = cube.solid_regions();
    crate::sort_into_solids(&mut cube).expect("sorted");
    assert_eq!(cube.solid_regions(), before);
}
