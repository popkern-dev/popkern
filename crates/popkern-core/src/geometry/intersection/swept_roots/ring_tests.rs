use super::super::tests::{Make, agrees_everywhere_by, ball, cone, cylinder, ring};
use super::*;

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
