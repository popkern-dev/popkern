//! What a point is told when the rays do not decide.

use super::*;
use crate::classify::point_in_solid_final;
use popkern_core::decision;

const TIED: RayVotes = RayVotes {
    inside: 3,
    outside: 3,
};

fn settled(body: &BRep, at: (f64, f64, f64)) -> Answer<PointClassification> {
    let boxes = crate::intersect::compute_face_aabbs(body);
    let at = Point3::new(at.0, at.1, at.2);
    settle(&at, body, &boxes, &Tolerance::default(), TIED)
}

/// A cube whose x = 1 face has no surface: its faces do not close, and
/// rays from its middle disagree.
pub(crate) fn cube_missing_a_side() -> BRep {
    let mut cube = BRep::unit_cube().unwrap();
    let boxes = crate::intersect::compute_face_aabbs(&cube);
    let (side, _) = *boxes
        .iter()
        .find(|(_, b)| b.min.x > 0.5)
        .expect("the cube has a side at x = 1");
    cube.faces[side].surface = None;
    cube
}

/// A tie used to be "on the boundary" wherever the point lay.
#[test]
fn a_tie_is_settled_by_where_the_point_lies() {
    use PointClassification::{Inside, OnBoundary, Outside};
    let bodies = [
        BRep::unit_cube().unwrap(),
        BRep::cylinder(1.0, 1.0).unwrap(),
    ];
    for body in &bodies {
        assert_eq!(settled(body, (0.3, 0.4, 0.5)), Answer::Known(Inside));
        assert_eq!(settled(body, (0.3, 0.4, 1.0e-6)), Answer::Known(Inside));
        assert_eq!(settled(body, (0.3, 0.4, 0.0)), Answer::Known(OnBoundary));
        assert_eq!(settled(body, (0.3, 0.4, -1.0e-6)), Answer::Known(Outside));
        assert_eq!(settled(body, (0.3, 0.4, 2.0)), Answer::Known(Outside));
    }
}

/// Rays that disagree about a body whose faces do not close: the
/// majority's guess was served as a verdict.
#[test]
fn faces_that_do_not_close_hold_nothing_decidedly() {
    let body = cube_missing_a_side();
    let boxes = crate::intersect::compute_face_aabbs(&body);
    let middle = Point3::new(0.5, 0.5, 0.5);
    let (answer, log) = decision::record(|| point_in_solid_final(&middle, &body, &boxes));
    assert!(
        matches!(
            answer,
            Answer::Undecided(UndecidedReason::RaysUndecided { inside, outside })
                if inside > 0 && outside > 0
        ),
        "{answer:?}"
    );
    assert!(
        log.details::<BoolDecision>()
            .any(|d| matches!(d, BoolDecision::RaysUndecided { .. })),
        "the dispute is recorded"
    );
}

/// Rays that agree are not asked again and record nothing.
#[test]
fn agreeing_rays_record_nothing() {
    let cube = BRep::unit_cube().unwrap();
    let boxes = crate::intersect::compute_face_aabbs(&cube);
    let middle = Point3::new(0.5, 0.5, 0.5);
    let (answer, log) = decision::record(|| point_in_solid_final(&middle, &cube, &boxes));
    assert_eq!(answer, Answer::Known(PointClassification::Inside));
    assert_eq!(log.details::<BoolDecision>().count(), 0);
}

/// A probe put beside a face reads its side of it however near it is; a
/// point on the face has none.
#[test]
fn a_point_within_the_tolerance_of_a_face_is_still_on_one_side_of_it() {
    use PointClassification::{Inside, OnBoundary, Outside};
    let cube = BRep::unit_cube().unwrap();
    let boxes = crate::intersect::compute_face_aabbs(&cube);
    let near = 0.5 * popkern_core::resolution::linear();
    for (z, side) in [(near, Inside), (-near, Outside), (0.0, OnBoundary)] {
        let at = Point3::new(0.3, 0.4, z);
        let class = settle(&at, &cube, &boxes, &Tolerance::default(), TIED);
        assert_eq!(class, Answer::Known(OnBoundary), "z = {z:e}");
        assert_eq!(
            side_read(class, &at, &cube, &boxes),
            Answer::Known(side),
            "z = {z:e}"
        );
    }
}
