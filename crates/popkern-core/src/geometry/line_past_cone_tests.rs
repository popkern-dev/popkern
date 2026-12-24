use std::f64::consts::FRAC_PI_4;

use super::LinePastCone;
use crate::geometry::Vec3;

const UP: Vec3 = Vec3 {
    x: 0.0,
    y: 0.0,
    z: 1.0,
};
const EVERYWHERE: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

#[test]
fn a_touch_is_a_distance_at_every_size() {
    // Across a square-cornered cone at height `r`, `depth` inside it.
    for r in [1e-4, 1e-2, 1.0] {
        let met = |depth: f64| {
            let from = Vec3::new(-7.0 * r, r - depth * 2f64.sqrt(), r);
            let line = LinePastCone::new(from, Vec3::new(1.0, 0.0, 0.0), UP, FRAC_PI_4).unwrap();
            line.contacts(EVERYWHERE, 1e-8, 1e-8)
        };
        for depth in [0.0, 0.5e-8, -0.5e-8] {
            let touch = met(depth);
            assert_eq!(touch.len(), 1, "{r} {depth}");
            assert!((touch[0] - 7.0 * r).abs() <= 1e-14 * r);
        }
        assert_eq!(met(3e-8).len(), 2, "{r}");
        assert!(met(-3e-8).is_empty(), "{r}");
    }
}

#[test]
fn a_line_along_a_ruling_meets_the_far_side_once() {
    // Beside a ruling the leading term is rounding: one root, and the
    // other so far off that it is nowhere.
    let ruling = Vec3::new(1.0, 0.0, 1.0);
    let line = LinePastCone::new(Vec3::new(0.0, 0.0, -1.0), ruling, UP, FRAC_PI_4).unwrap();
    for range in [EVERYWHERE, (-10.0, 10.0)] {
        let met = line.crossings(range);
        assert_eq!(met.len(), 1, "{met:?}");
        assert!((met[0] - 0.5).abs() < 1e-14);
    }
}

#[test]
fn a_steep_line_crosses_each_nappe() {
    let line = LinePastCone::new(Vec3::new(0.5, 0.0, 900.0), UP, UP, FRAC_PI_4).unwrap();
    let met = line.contacts(EVERYWHERE, 1e-8, 1e-8);
    assert_eq!(met.len(), 2);
    assert!((met[0] + 900.5).abs() < 1e-12 && (met[1] + 899.5).abs() < 1e-12);
    // Through the apex the two are one place.
    let through = LinePastCone::new(UP, UP, UP, FRAC_PI_4).unwrap();
    assert_eq!(through.contacts(EVERYWHERE, 1e-8, 1e-8), vec![-1.0]);
}
