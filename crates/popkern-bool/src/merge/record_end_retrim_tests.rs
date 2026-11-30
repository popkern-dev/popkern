use super::*;

/// A quarter of a circle of radius 1000, a rational quadratic.
fn arc() -> NurbsCurve {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    NurbsCurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(1000.0, 0.0, 0.0),
            Point3::new(1000.0, 1000.0, 0.0),
            Point3::new(0.0, 1000.0, 0.0),
        ],
        weights: vec![1.0, w, 1.0],
    }
}

fn on_circle(c: &NurbsCurve) -> f64 {
    let (a, b) = c.parameter_range();
    (0..=40)
        .map(|k| {
            let p = c.point_at(a + (b - a) * k as f64 / 40.0);
            (p.distance_to(&Point3::new(0.0, 0.0, 0.0)) - 1000.0).abs()
        })
        .fold(0.0, f64::max)
}

/// A node 4.6e-4 along the circle past either end, or short of it: the
/// end moves along the circle onto the node, the arc staying on its
/// circle (negative control: the end control point dragged there leaves
/// the circle by 1e-4).
#[test]
fn an_end_moves_along_its_circle_onto_the_node() {
    let angle = |a: f64| Point3::new(1000.0 * a.cos(), 1000.0 * a.sin(), 0.0);
    let step = 4.6e-4 / 1000.0;
    let half_pi = std::f64::consts::FRAC_PI_2;
    for (at_start, node) in [
        (true, angle(-step)),
        (true, angle(step)),
        (false, angle(half_pi + step)),
        (false, angle(half_pi - step)),
    ] {
        let moved = retrim_end(&arc(), at_start, node, 1e-6).expect("moved along");
        let (a, b) = moved.parameter_range();
        let end = moved.point_at(if at_start { a } else { b });
        assert!(end.distance_to(&node) < 1e-9, "{at_start}: end {end:?}");
        assert!(
            on_circle(&moved) < 1e-9,
            "{at_start}: off by {}",
            on_circle(&moved)
        );
    }
    let mut dragged = arc();
    dragged.control_points[0] = angle(-step);
    assert!(
        on_circle(&dragged) > 5e-5,
        "the control's drag stays on the circle"
    );
}

/// A node off the record is not reached along it.
#[test]
fn a_node_off_the_record_is_left_to_the_drag() {
    assert!(retrim_end(&arc(), true, Point3::new(1000.0, -1e-3, 5e-4), 1e-6).is_none());
}
