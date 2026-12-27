use super::*;

/// The slopes are the shift's, and the ranges hold it.
#[test]
fn a_shift_is_read_the_same_everywhere() {
    let shift = Shift::new(6.2, -3.0e-8, 0.7).expect("narrow");
    assert_eq!(shift.at(6.2), [-3.0e-8, 0.0, 0.0]);
    assert_eq!(shift.at(6.2 + 1.000001 * shift.width), [0.0; 3]);
    let shifts = Shifts(vec![shift]);
    let third = shifts.third((6.2, 6.2));
    let step = 1.0e-4 * shift.width;
    for k in -110..=110 {
        let theta = 6.2 + shift.width * f64::from(k) / 100.0 - std::f64::consts::TAU;
        let [here, slope, bend] = shifts.at(theta);
        let (before, after) = (shifts.at(theta - step), shifts.at(theta + step));
        let size = shift.by.abs();
        assert!((slope - (after[0] - before[0]) / (2.0 * step)).abs() < 1e-5 * size / shift.width);
        assert!(
            (bend - (after[1] - before[1]) / (2.0 * step)).abs()
                < 1e-2 * size / shift.width.powi(2)
        );
        assert!((after[2] - before[2]).abs() <= 2.0 * step * third * 1.001);
        for wide in [0.0, 0.03, 0.4, 3.0] {
            let half = 0.5 * wide * shift.width;
            let range = shifts.over(Interval::spanning(theta - half, theta + 2.0 * half));
            assert!(range.lo() <= here && here <= range.hi(), "{k} {wide}");
        }
    }
}

/// Its bend is small beside the equation's: a level bending past zero still
/// turns round once.
#[test]
fn a_shifted_level_keeps_its_shape() {
    let (by, bend) = (2.0e-8, -0.9);
    let shift = Shift::new(1.0, by, bend).expect("narrow");
    for k in 1..=200 {
        let x = shift.width * f64::from(k) / 100.0;
        let level = by + 0.5 * bend * x * x - shift.at(1.0 + x)[0];
        assert!(level < 0.0, "{level:e} at {k}");
    }
    assert!(Shift::new(1.0, by, 1.0e-9).is_none());
}

#[test]
fn places_too_near_each_other_are_not_told_apart() {
    let one = Shift::new(1.0, 1.0e-8, 1.0).expect("narrow");
    let mut all = Shifts::default();
    assert!(all.with(one).is_some());
    assert!(
        all.with(one).is_some() && all.0.len() == 1,
        "the same circle"
    );
    let beside = Shift::new(1.0 + one.width, 1.0e-8, 1.0).expect("narrow");
    assert!(all.with(beside).is_none());
    let apart = Shift::new(1.0 + 3.0 * one.width, 1.0e-8, 1.0).expect("narrow");
    assert!(all.with(apart).is_some() && all.0.len() == 2);
}
