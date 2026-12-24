use super::{circles_meet, half_chord, half_chord_or_touch};

#[test]
fn a_chord_keeps_its_digits_beside_a_touch() {
    // A line 2^-40 inside a unit circle: the chord is known to the last
    // digit, and squares taken first lose a third of them.
    let inside = 2f64.powi(-40);
    let half = half_chord(1.0, 1.0 - inside).unwrap();
    let truth = (inside * (2.0 - inside)).sqrt();
    assert!((half - truth).abs() <= 2.0 * f64::EPSILON * truth);
    assert_eq!(half_chord(1.0, 1.0), Some(0.0));
    assert_eq!(half_chord(1.0, 1.0 + f64::EPSILON), None);
    assert_eq!(half_chord(f64::NAN, 0.5), None);
}

#[test]
fn circles_meet_where_a_right_triangle_says() {
    let met = circles_meet(5.0, 3.0, 4.0).unwrap();
    assert!((met.along - 1.8).abs() < 1e-15 && (met.half - 2.4).abs() < 1e-15);
    // One inside the other, apart, and with one centre.
    assert_eq!(circles_meet(1.0, 5.0, 3.0), None);
    assert_eq!(circles_meet(9.0, 5.0, 3.0), None);
    assert_eq!(circles_meet(0.0, 3.0, 3.0), None);
    // Touching from outside and from inside.
    let (outside, inside) = (circles_meet(8.0, 5.0, 3.0), circles_meet(2.0, 5.0, 3.0));
    assert_eq!(outside.map(|m| (m.along, m.half)), Some((5.0, 0.0)));
    assert_eq!(inside.map(|m| (m.along, m.half)), Some((5.0, 0.0)));
}

#[test]
fn a_line_just_outside_touches() {
    assert_eq!(half_chord(1.0, 1.0_f64.next_up()), None);
    assert_eq!(half_chord_or_touch(1.0, 1.0_f64.next_up()), 0.0);
    assert_eq!(half_chord_or_touch(5.0, -3.0), 4.0);
}
