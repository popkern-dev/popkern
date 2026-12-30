use super::*;
use crate::geometry::curve::CurveEval as _;

const RADIUS: f64 = 1.2;
const WINDOW: (f64, f64) = (-4.5, 4.5);

/// A plane leaning `lean` off the z axis, `x` from it at height 0.
fn leaning(x: f64, lean: f64) -> (Leaning, Point3, Vec3) {
    let turned = Vec3::new(0.6 * lean.pcos(), 0.8 * lean.pcos(), lean.psin());
    let on = Point3::new(0.6 * x, 0.8 * x, 0.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let rod = (Point3::new(0.0, 0.0, 0.0), axis, RADIUS);
    (Leaning::new((on, turned), rod).unwrap(), on, turned)
}

/// Every arc lies on the plane and the cylinder to rounding, whatever the lean.
#[test]
fn an_arc_of_a_long_ellipse_is_on_both_surfaces() {
    for lean in [1e-13, 1e-10, 2e-5, -2e-5, 1e-3] {
        for x in [-1.1, 0.0, 0.7] {
            let (section, on, normal) = leaning(x, lean);
            let arcs = section.arcs(WINDOW, 1e-8).expect("longer than the window");
            assert_eq!(arcs.len(), 2, "lean {lean} at {x}");
            for arc in &arcs {
                for k in 0..=40 {
                    let p = arc.point_at(k as f64 / 40.0);
                    let off = (p - on).dot(&normal).abs();
                    let round = (p.x.phypot(p.y) - RADIUS).abs();
                    assert!(off.max(round) < 1e-14, "lean {lean} at {x}: {off} {round}");
                }
                let ends = [arc.point_at(0.0).z, arc.point_at(1.0).z];
                let at_ends = [WINDOW.0, WINDOW.1];
                for (z, end) in ends.iter().zip(at_ends) {
                    let slack = 1e-15 / lean.abs();
                    assert!(
                        (z - end).abs() <= 1e-12 + slack,
                        "lean {lean}: {z} for {end}"
                    );
                }
            }
        }
    }
}

/// Where the ellipse ends in the window one arc runs round its end.
#[test]
fn a_plane_leaving_the_rod_in_the_window_cuts_one_arc_round_its_end() {
    for side in [1.0, -1.0] {
        let (section, on, normal) = leaning(side * RADIUS, 1e-4);
        let arcs = section.arcs(WINDOW, 1e-8).expect("longer than the window");
        assert_eq!(arcs.len(), 1);
        let ends = [arcs[0].point_at(0.0), arcs[0].point_at(1.0)];
        assert!((ends[0].z - ends[1].z).abs() < 1e-9, "both at one end");
        let ruled = |k: usize| arcs[0].point_at(k as f64 / 40.0);
        let tip = (0..=40).map(|k| ruled(k).z.abs()).fold(f64::MAX, f64::min);
        assert!(tip < 0.1, "through the end at height 0: {tip}");
        for k in 0..=40 {
            assert!((ruled(k) - on).dot(&normal).abs() < 1e-14);
        }
    }
}

/// Lines stand for it only while nobody can tell; a short ellipse is whole.
#[test]
fn lines_and_whole_ellipses_have_their_own_reach() {
    let off = 1e-9;
    assert!(leaning(0.5, 1e-12).0.is_straight(WINDOW, off));
    assert!(!leaning(0.5, 2e-5).0.is_straight(WINDOW, off));
    assert!(leaning(0.5, 0.3).0.arcs(WINDOW, 1e-8).is_none());
    let beside = leaning(RADIUS - 5e-9, 1e-12).0;
    assert!(beside.arcs(WINDOW, 1e-8).unwrap().is_empty(), "a touch");
}
