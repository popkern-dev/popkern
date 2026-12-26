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
