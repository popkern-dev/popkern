use super::super::tests::{Make, agrees_everywhere_by, ball, cone, cylinder, ring};
use super::*;
use crate::geometry::Vec3;

fn agrees(other: Make, seed: u64) {
    agrees_everywhere_by(sweep_ring, ring, other, seed, 60);
}

#[test]
fn a_ring_and_a_cylinder_meet_anywhere() {
    agrees(cylinder, 21);
}

#[test]
fn a_ring_and_a_cone_meet_anywhere() {
    agrees(cone, 22);
}

#[test]
fn a_ring_and_a_ball_meet_anywhere() {
    agrees(ball, 23);
}

/// A cylinder inside the tube, half as thick, lying along the ring's
/// outermost circle: the two bend past each other both ways, so on the ring
/// they cross and half the resolution off it their branches pass each other
/// by with nothing between them. That is told, not answered with two curves
/// that never meet (FT-V 10116236); thirty resolutions off they are apart.
#[test]
fn branches_within_the_resolution_of_crossing_are_told() {
    let turn = (0.0, TAU);
    let ring = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 3.0e-3,
        minor_radius: 1.0e-3,
    };
    let tolerance = Tolerance::default();
    let at = |off: f64| {
        let cylinder = SurfaceGeometry::Cylinder {
            origin: Point3::new(3.5e-3 + off * tolerance.linear(), -5.0e-3, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0),
            radius: 0.5e-3,
        };
        let windows = ((turn, turn), (turn, (0.0, 1.0e-2)));
        sweep_ring((&ring, windows.0), (&cylinder, windows.1), &tolerance)
    };
    for off in [-0.5, 0.5] {
        assert!(matches!(at(off), Err(SweepDeclined::NearTouch)), "{off}");
    }
    for off in [-30.0, 0.0, 30.0] {
        assert!(at(off).is_ok(), "{off}: {:?}", at(off).err());
    }
}
