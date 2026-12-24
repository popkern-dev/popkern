use popkern_core::geometry::Vec3;
use popkern_core::topology::entity_history::Origin;

use super::*;
use crate::{BoolOperation, boolean};

/// A box from the origin's corner `at`, `size` a side.
fn block(at: (f64, f64, f64), size: (f64, f64, f64)) -> BRep {
    let p = |x: f64, y: f64| Point3::new(at.0 + x * size.0, at.1 + y * size.1, at.2);
    let profile = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
    BRep::prism(&profile, Vec3::Z, size.2).unwrap()
}

fn found(result: &BRep, operands: &[&BRep]) -> Vec<HistoryDisagreement> {
    disagreements("test", result, operands, &Tolerance::default())
}

/// Two boxes flush on a side, crossing: every entity's account holds, in
/// each operation, coincident faces and edges said of both.
#[test]
fn a_boolean_says_where_everything_came_from() {
    let a = block((0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let b = block((0.5, 0.25, 0.0), (1.0, 0.5, 1.0));
    for op in [
        BoolOperation::Union,
        BoolOperation::Intersection,
        BoolOperation::Subtraction,
    ] {
        let result = boolean(op, a.clone(), b.clone()).unwrap();
        assert_eq!(result.unstated(&[&a, &b]), Vec::new(), "{op:?}");
        assert!(
            found(&result, &[&a, &b]).is_empty(),
            "{op:?}: {:?}",
            found(&result, &[&a, &b])
        );
    }
    let common = boolean(BoolOperation::Intersection, a.clone(), b.clone()).unwrap();
    let of_both = common
        .faces
        .keys()
        .filter(|&f| matches!(common.origin(f.into()), Origin::Piece(of) if of.len() == 2));
    assert_eq!(
        of_both.count(),
        2,
        "the top and the bottom are both operands\u{2019}"
    );
}

/// The control: an account changed by hand is found wrong, both ways.
#[test]
fn a_wrong_account_is_found() {
    let a = block((0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let b = block((0.5, 0.25, -0.5), (1.0, 0.5, 2.0));
    let mut result = boolean(BoolOperation::Subtraction, a.clone(), b.clone()).unwrap();
    assert!(found(&result, &[&a, &b]).is_empty());
    let mut faces = result.faces.keys();
    let (one, other) = (faces.next().unwrap(), faces.next().unwrap());
    result.set_origin(one, result.origin(other.into()));
    let wrong = found(&result, &[&a, &b]);
    let kinds: Vec<Mismatch> = wrong.iter().map(|d| d.mismatch).collect();
    assert_eq!(kinds, [Mismatch::NotThere, Mismatch::NotSaid], "{wrong:?}");
    result.set_origin(one, Origin::Unstated);
    assert_eq!(result.unstated(&[&a, &b]), [one.into()]);
}

/// A ball sunk into a wall by half the tolerance dents it by less than
/// the tolerance: the dent is the ball's alone, though every point of it
/// lies on the wall too.
#[test]
fn surfaces_that_only_touch_are_not_one() {
    let wall = block((-0.5, -0.5, -1.25), (1.0, 1.0, 1.0));
    let ball = BRep::sphere(0.25).unwrap();
    let top = |f: &FaceHandle| {
        let ring = wall.face_outer_loop_positions(*f);
        ring.iter().all(|p| p.z == -0.25)
    };
    let top = wall.faces.keys().find(top).unwrap();
    let round = ball.faces.keys().next().unwrap();
    let touch = Point3::new(0.0, 0.0, -0.25);
    let on = 10.0 * Tolerance::default().linear();
    assert!(!one_surface((&ball, round), (&wall, top), &touch, 0.1, on));
    assert!(one_surface((&wall, top), (&wall, top), &touch, 0.1, on));
    assert!(one_surface((&ball, round), (&ball, round), &touch, 0.1, on));
}

/// A block standing against a wall is no part of what is left of the wall:
/// their faces look at each other. Laid flush, their tops look one way, and
/// a common part that names only one of them is found.
#[test]
fn a_body_that_only_touches_is_no_source() {
    let a = block((0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let beside = block((1.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let alone = a.clone().as_result();
    assert!(found(&alone, &[&a, &beside]).is_empty());
    let over = block((0.0, 0.0, 0.0), (2.0, 1.0, 1.0));
    let faces = found(&alone, &[&a, &over])
        .iter()
        .filter(|d| matches!(d.entity, EntityHandle::Face(_)))
        .count();
    assert_eq!(faces, 5, "all but the side inside the longer block");
}
