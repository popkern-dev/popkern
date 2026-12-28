use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use super::super::self_intersection_uv_containment::{
    RawLoopSample, TrimContainment, UvPoint, point_in_uv_loop,
};
use super::ruled_row_polygon;

fn raw(points: &[(f64, f64)]) -> Vec<RawLoopSample> {
    points
        .iter()
        .map(|&(u, v)| RawLoopSample {
            uv: UvPoint { u, v },
            row_jump_before: false,
        })
        .collect()
}

/// A sphere chart's poles: v = 0 and v = π.
fn on_row(v: f64) -> bool {
    v.abs() < 1e-9 || (v - PI).abs() < 1e-9
}

fn inside(polygon: &[UvPoint], u: f64, v: f64) -> bool {
    matches!(
        point_in_uv_loop(UvPoint { u, v }, polygon, 1e-9),
        TrimContainment::Interior
    )
}

/// A whole sphere's loop: down one seam side and up the other, both
/// stored at one u. The runs along the poles are a whole period, and
/// the polygon is the whole chart.
#[test]
fn a_seam_loop_on_one_branch_is_the_whole_chart() {
    let samples = raw(&[
        (0.0, PI),
        (0.0, FRAC_PI_2),
        (0.0, 0.0),
        (0.0, 0.0),
        (0.0, FRAC_PI_2),
        (0.0, PI),
    ]);
    let polygon = ruled_row_polygon(&samples, &on_row, TAU, false).expect("closes");
    let width = polygon.iter().map(|p| p.u).fold(f64::MIN, f64::max)
        - polygon.iter().map(|p| p.u).fold(f64::MAX, f64::min);
    assert!((width - TAU).abs() < 1e-9, "{polygon:?}");
}

/// Viviani's cut with the ball's pole (v = π) at the double point: the
/// loop runs down a seam side, along the far pole, up the other side,
/// and through the pole three times round two lobe tongues hanging
/// from it. The tongues are outside the face, the band below them and
/// the pole's sectors between them inside.
#[test]
fn a_loop_visiting_a_pole_three_times_bounds_the_face_once() {
    let s = 3.0 * FRAC_PI_2;
    let samples = raw(&[
        (s, PI),
        (s, FRAC_PI_2),
        (s, 0.0),
        (s + TAU, 0.0),
        (s + TAU, FRAC_PI_2),
        (s + TAU, PI),
        (s + FRAC_PI_4, PI),
        (s + FRAC_PI_2, FRAC_PI_2),
        (s + 3.0 * FRAC_PI_4, PI),
        (s + 5.0 * FRAC_PI_4, PI),
        (s + 3.0 * FRAC_PI_2, FRAC_PI_2),
        (s + 7.0 * FRAC_PI_4, PI),
    ]);
    let polygon = ruled_row_polygon(&samples, &on_row, TAU, false).expect("closes");
    let at = |du: f64, v: f64| inside(&polygon, s + du, v) || inside(&polygon, s + du - TAU, v);
    assert!(!at(FRAC_PI_2, 2.9), "inside the first tongue");
    assert!(!at(3.0 * FRAC_PI_2, 2.9), "inside the second tongue");
    assert!(at(FRAC_PI_2, 1.0), "below the tongues");
    assert!(at(PI, 3.0), "between the tongues at the pole");
    assert!(at(0.1, 3.1), "beside the seam at the pole");
}

/// A loop that never runs along a pole row is left to the folded
/// assembly.
#[test]
fn a_loop_off_the_poles_is_not_ruled() {
    let samples = raw(&[(0.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)]);
    assert!(ruled_row_polygon(&samples, &on_row, TAU, true).is_none());
}

/// A closed NURBS ball (period 1) less two lobes meeting at its pole, one
/// across the closure: the flag that goes more than once round the pole
/// closes nothing, and the other's polygon leaves both lobes out.
#[test]
fn lobes_meeting_at_a_pole_are_left_out() {
    let samples = raw(&[
        (1.0, 0.0),
        (1.0, 0.45),
        (1.0, 0.888),
        (0.0, 0.888),
        (0.031, 0.941),
        (0.036, 1.0),
        (0.371, 1.0),
        (0.355, 0.868),
        (0.421, 0.787),
        (0.504, 0.870),
        (0.536, 1.0),
        (0.871, 1.0),
        (0.911, 0.918),
        (1.0, 0.888),
        (1.0, 0.45),
        (1.0, 0.0),
    ]);
    let on_row = |v: f64| v.abs() < 1e-9 || (v - 1.0).abs() < 1e-9;
    assert!(ruled_row_polygon(&samples, &on_row, 1.0, true).is_none());
    let polygon = ruled_row_polygon(&samples, &on_row, 1.0, false).expect("closes");
    let holds = |u: f64, v: f64| (-3..=3).any(|k| inside(&polygon, u + f64::from(k), v));
    assert!(holds(0.42, 0.78) && holds(0.95, 0.8) && holds(0.2, 0.95));
    assert!(!holds(0.42, 0.80) && !holds(0.95, 0.95) && !holds(0.01, 0.97));
}

/// A turned ball's seam, its two trims leaning 4e-10 from pole to pole: the
/// slit between them on one side has an area, and was taken for the face.
#[test]
fn a_leaning_seam_bounds_the_ball_not_the_slit() {
    let samples = raw(&[
        (0.061_233_040_83, 0.0),
        (0.061_233_040_70, 1.5),
        (0.061_233_040_58, PI),
        (0.061_233_040_31 + TAU, PI),
        (0.061_233_040_57 + TAU, 1.5),
        (0.061_233_040_83 + TAU, 0.0),
    ]);
    for ccw in [true, false] {
        let polygon = ruled_row_polygon(&samples, &on_row, TAU, ccw).expect("closes");
        let holds = |u: f64| (-1..=1).any(|k| inside(&polygon, u + f64::from(k) * TAU, 1.0));
        assert!(holds(0.5) && holds(3.0) && holds(6.0), "{ccw}: {polygon:?}");
    }
}
