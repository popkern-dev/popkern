use super::v_lifts;
use popkern_core::geometry::Point3;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::topology::HalfEdgeHandle;
use std::f64::consts::{PI, TAU};

fn line(a: (f64, f64), b: (f64, f64)) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(a.0, a.1, 0.0), Point3::new(b.0, b.1, 0.0)],
        weights: vec![1.0, 1.0],
    }
}

/// A torus face on the half tube v in [π, 2π] (scene 530's AB face 9).
fn half_tube() -> Vec<(HalfEdgeHandle, NurbsCurve)> {
    vec![
        (HalfEdgeHandle::default(), line((4.5, PI), (5.7, PI))),
        (HalfEdgeHandle::default(), line((5.7, PI), (5.7, TAU))),
        (HalfEdgeHandle::default(), line((5.7, TAU), (4.5, TAU))),
        (HalfEdgeHandle::default(), line((4.5, TAU), (4.5, PI))),
    ]
}

/// A plane record winding once round the tube, authored on v in
/// [-0.8, 5.5]: its stretch below v = 0 meets the face only a period up,
/// so that lift is taken beside the identity (scene 530: on the identity
/// alone the face saw one crossing and dropped the record as outside).
#[test]
fn a_record_winding_round_the_tube_is_lifted_a_v_period() {
    let winding = line((5.0, -0.8), (5.0, 5.5));
    assert_eq!(v_lifts(&half_tube(), &winding, TAU), vec![0.0, TAU]);
}

/// A record inside the face's v window, or wholly off it on the far side
/// of a lift's reach, gets the identity alone: no extra crossing passes.
#[test]
fn a_record_within_the_window_keeps_the_identity_alone() {
    let inside = line((4.8, 3.5), (5.2, 5.0));
    assert_eq!(v_lifts(&half_tube(), &inside, TAU), vec![0.0]);
    let below = line((4.8, 0.5), (5.2, 2.5));
    assert_eq!(v_lifts(&half_tube(), &below, TAU), vec![0.0]);
}
