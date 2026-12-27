use super::super::circles::Family;
use super::*;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};

fn ring_and_ball() -> (SurfaceGeometry, SurfaceGeometry) {
    let ring = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 1.0,
        minor_radius: 0.3,
    };
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(1.0, 0.0, 0.3),
        radius: 0.3,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    (ring, ball)
}

/// The circle through the ball's middle meets it a sixth of a turn either
/// side of its top.
#[test]
fn two_roots_in_one_range_are_told_apart() {
    let (ring, ball) = ring_and_ball();
    let circles = Circles::of(Family::RoundTheTube, &ring, &ball).expect("round");
    let boxes = Boxes::new(&circles);
    let roots = boxes.roots((-0.01, 0.01), (-0.5, 4.0)).expect("told apart");
    let (low, high) = (30.0_f64.to_radians(), 150.0_f64.to_radians());
    assert_eq!(roots.len(), 2, "{roots:?}");
    for (b, root) in roots.iter().zip([low, high]) {
        assert!(b.lo < root && root < b.hi, "{b:?}");
    }
}

/// Where the roots end in each other within the cell, or one lies at the
/// range's end, no number of them is claimed.
#[test]
fn a_turn_in_the_cell_is_not_told() {
    let (ring, ball) = ring_and_ball();
    let circles = Circles::of(Family::RoundTheTube, &ring, &ball).expect("round");
    let boxes = Boxes::new(&circles);
    let turn = circles.turn_beside((0.29, 1.5)).expect("a turn").0;
    let across = (turn - 1.0e-3, turn + 1.0e-3);
    assert_eq!(boxes.roots(across, (0.5, 2.6)).map(|r| r.len()), None);
    let low = 30.0_f64.to_radians();
    assert_eq!(
        boxes.roots((-0.01, 0.01), (low, 1.5)).map(|r| r.len()),
        None
    );
}
