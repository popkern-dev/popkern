use super::LinePastRound;
use crate::geometry::Vec3;

/// 0.1 mm, 10 mm and a metre.
const SIZES: [f64; 3] = [1e-4, 1e-2, 1.0];

/// A line `depth` inside a round of radius `r`, running at `speed`.
fn line(r: f64, depth: f64, speed: f64) -> LinePastRound {
    let from = Vec3::new(3.0 * r, r - depth, 0.0);
    LinePastRound::centre(from, Vec3::new(-speed, 0.0, 0.0)).unwrap()
}

#[test]
fn a_touch_is_a_distance_at_every_size_and_speed() {
    let tolerance = 1e-8;
    for r in SIZES {
        for speed in [1e-3, 1.0, 40.0] {
            let met = |depth: f64| line(r, depth, speed).contacts(r, tolerance, tolerance);
            let middle = 3.0 * r / speed;
            for depth in [0.0, 0.5e-8, -0.5e-8] {
                let touch = met(depth);
                assert_eq!(touch.len(), 1, "{r} {speed} {depth}");
                assert!((touch[0] - middle).abs() <= 1e-14 * middle);
            }
            let crossed = met(3e-8);
            assert_eq!(crossed.len(), 2, "{r} {speed}");
            let half = (3e-8 * (2.0 * r - 3e-8)).sqrt() / speed;
            // The depth itself is known to the size's rounding.
            assert!((0.5 * (crossed[1] - crossed[0]) - half).abs() <= 1e-7 * half);
            assert!(met(-3e-8).is_empty(), "{r} {speed}");
        }
    }
}

#[test]
fn a_line_along_the_axis_has_no_nearest_place() {
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let from = Vec3::new(1.0, 0.0, 5.0);
    assert_eq!(LinePastRound::axis(from, axis * 2.0, axis), None);
    let slanted = LinePastRound::axis(from, Vec3::new(-1.0, 0.0, 1.0), axis).unwrap();
    assert_eq!(slanted.crossings(0.5), Some([0.5, 1.5]));
    // Passing outside, it is met where it comes nearest if asked.
    let past = LinePastRound::centre(Vec3::new(-1.0, 1.1, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    assert_eq!(past.crossings(1.0), None);
    assert_eq!(past.crossings_within(1.0, 0.2), Some([1.0, 1.0]));
}
