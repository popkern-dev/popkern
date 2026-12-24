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

/// A union that keeps a step one and a half tolerances high leaves edges
/// that long, their middles within the tolerance of the edges they stand
/// on: no pieces of those.
#[test]
fn an_edge_as_short_as_the_tolerance_is_no_piece_of_what_it_ends_on() {
    let step = 1.5 * Tolerance::default().linear();
    let a = block((0.0, 0.0, 0.0), (0.01, 0.01, 0.01));
    let b = block((0.01, 0.0, 0.0), (0.01, 0.01, 0.01 + step));
    let joined = boolean(BoolOperation::Union, a.clone(), b.clone()).unwrap();
    assert_eq!(joined.faces.len(), 8, "the step stays");
    assert!(found(&joined, &[&a, &b]).is_empty());
}

/// A point on one turn of a coil is found there, wherever the general
/// search ends.
#[test]
fn a_point_on_a_coil_is_found_on_its_own_turn() {
    use popkern_core::geometry::PortableMath;
    let turns = 12.0;
    let at = |s: f64| {
        let angle = TAU * turns * s;
        Point3::new(angle.pcos(), angle.psin(), 0.45 * turns * s)
    };
    let params: Vec<f64> = (0..=600).map(|i| f64::from(i) / 600.0).collect();
    let points: Vec<Point3> = params.iter().map(|&s| at(s)).collect();
    let coil = popkern_core::geometry::fitting::interpolate_curve(&points, &params, 3).unwrap();
    let on = CurveOnEdge {
        geometry: CurveGeometry::Nurbs(coil),
        t_start: 0.0,
        t_end: 1.0,
    };
    for i in 1..60 {
        let p = on.geometry.point_at(f64::from(i) / 60.0);
        let t = foot_on_some_turn(&on, &p).unwrap();
        assert!(on.geometry.point_at(t).distance_to(&p) < 1e-7, "{i}");
    }
}

/// The public account of a boolean is the one its pieces were cut by: a
/// blind pocket takes nothing whole from the block, uses every face of the
/// tool but its top, and leaves no question open.
#[test]
fn a_boolean_reports_what_it_deleted() {
    let a = block((0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let b = block((0.25, 0.25, 0.5), (0.5, 0.5, 1.0));
    let (result, history) =
        crate::boolean_with_provenance(BoolOperation::Subtraction, &a, &b).unwrap();
    assert!(history.unstated.is_empty());
    let deleted: Vec<_> = history
        .deleted
        .iter()
        .filter(|(_, e)| matches!(e, EntityHandle::Face(_)))
        .collect();
    let top = b.faces.iter().find(|(f, _)| {
        let ring = b.face_outer_loop_positions(*f);
        ring.iter().all(|p| p.z > 1.4)
    });
    assert_eq!(deleted, vec![&(1, top.unwrap().0.into())]);
    assert_eq!(result.faces.len(), 11);
}
