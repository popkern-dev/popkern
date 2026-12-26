use super::*;

/// The two halves of a thin wafer read as the outside of it and as the
/// inside of the space about it, whichever way its faces are told, and so
/// does a ball.
#[test]
fn a_thin_piece_is_told_from_the_space_about_it() {
    let square =
        [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(x, y)| Point3::new(x, y, 5.0));
    let wafer = BRep::prism(&square, Vec3::Z, 1e-5).expect("wafer");
    for body in [wafer, BRep::sphere(1.0).expect("ball")] {
        let all = |sign: f64| -> Vec<_> { body.faces.keys().map(|f| (f, sign)).collect() };
        assert_eq!(body.sides_enclose(&all(1.0)), Answer::Known(true));
        assert_eq!(body.sides_enclose(&all(-1.0)), Answer::Known(false));
        assert!(body.enclosed_signed_volume(&all(1.0)).expect("read") > 0.0);
        assert!(body.enclosed_signed_volume(&all(-1.0)).expect("read") < 0.0);
    }
}
