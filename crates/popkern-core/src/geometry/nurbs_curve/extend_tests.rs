use super::*;

/// A quarter of the unit circle as a rational quadratic, split in two
/// spans so the end span is not the whole curve.
fn quarter_circle() -> NurbsCurve {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        weights: vec![1.0, w, 1.0],
    };
    arc.insert_knot(0.4).expect("an interior knot")
}

#[test]
fn a_circle_continued_past_either_end_stays_on_its_circle() {
    let arc = quarter_circle();
    for t in [1.05, 1.2, -0.05, -0.2] {
        let longer = arc.extended_to(t).expect("continued");
        let (a, b) = longer.parameter_range();
        assert!((a.min(b) - t.min(0.0)).abs() < 1e-15 && (b - t.max(1.0)).abs() < 1e-15);
        for k in 0..=20 {
            let s = a + (b - a) * k as f64 / 20.0;
            let r = longer.point_at(s).distance_to(&Point3::new(0.0, 0.0, 0.0));
            assert!((r - 1.0).abs() < 1e-12, "t {t} s {s}: radius {r}");
        }
        // Parameters within the old range are unchanged.
        for s in [0.0, 0.3, 0.4, 0.7, 1.0] {
            let d = longer.point_at(s).distance_to(&arc.point_at(s));
            assert!(d < 1e-12, "t {t} s {s}: moved {d}");
        }
    }
}

/// A polynomial cubic continues as the same polynomial.
#[test]
fn a_cubic_continues_as_its_polynomial() {
    let cubic = |s: f64| Point3::new(s, s * s, s * s * s - 0.5 * s);
    // The Bézier form of the cubic over [0, 1].
    let bez = NurbsCurve {
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0 / 3.0, 0.0, -1.0 / 6.0),
            Point3::new(2.0 / 3.0, 1.0 / 3.0, -1.0 / 3.0),
            Point3::new(1.0, 1.0, 0.5),
        ],
        weights: vec![1.0; 4],
    };
    for s in [0.0, 0.5, 1.0] {
        assert!(bez.point_at(s).distance_to(&cubic(s)) < 1e-14);
    }
    let longer = bez.extended_to(1.3).expect("continued");
    for s in [1.1, 1.2, 1.3] {
        assert!(longer.point_at(s).distance_to(&cubic(s)) < 1e-12, "s {s}");
    }
}

#[test]
fn a_continuation_within_the_range_is_refused() {
    assert!(quarter_circle().extended_to(0.5).is_err());
}
