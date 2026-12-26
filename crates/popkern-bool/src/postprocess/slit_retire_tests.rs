use super::*;

/// A ball bounded by its own seam is a whole ball, not a weave, and stays.
/// Recorded failing state: it was retired, and the void a ball leaves in a
/// three-body result was lost (corpus SL-X3 665).
#[test]
fn a_whole_ball_on_its_seam_is_not_a_slit() {
    let mut ball = BRep::sphere(1.0).expect("sphere");
    let faces = ball.faces.len();
    assert_eq!(retire_pure_slit_faces(&mut ball), 0);
    assert_eq!(ball.faces.len(), faces);
}

/// The same outline with both seam copies on one line encloses nothing.
#[test]
fn a_weave_run_out_and_back_is_retired() {
    let mut ball = BRep::sphere(1.0).expect("sphere");
    let face = ball.faces.keys().next().expect("a face");
    let first = ball.loops[ball.faces[face].outer_loop].half_edge;
    let back = ball.half_edges[first].mate().expect("a mate");
    let reversed = ball.half_edges[first]
        .pcurve
        .as_ref()
        .expect("a pcurve")
        .reversed();
    ball.set_fin_pcurve(back, Some(reversed));
    assert_eq!(retire_pure_slit_faces(&mut ball), 1);
}
