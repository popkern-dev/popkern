//! Every point of a curve is found on it, however the curve is written.

use super::*;
use crate::geometry::curve::closest_point_in_window;

/// A polyline of `n` spans three times round a slowly rising ring, its knots
/// crowded toward one end.
fn coil(n: usize) -> NurbsCurve {
    let points: Vec<Point3> = (0..=n)
        .map(|k| {
            let a = 6.0 * std::f64::consts::PI * k as f64 / n as f64;
            Point3::new(a.cos(), a.sin(), 0.01 * a)
        })
        .collect();
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|k| (k as f64 / n as f64).powi(4)));
    knots.push(1.0);
    NurbsCurve {
        degree: 1,
        knots,
        weights: vec![1.0; points.len()],
        control_points: points,
    }
}

#[test]
fn a_curve_of_many_spans_holds_each_of_its_points() {
    let c = coil(1500);
    for k in 0..=700 {
        let p = c.point_at((f64::from(k) / 700.0).powi(4));
        let t = c.closest_point(&p).expect("a parameter");
        let off = c.point_at(t).distance_to(&p);
        assert!(off < 1.0e-14, "{k}: {off:e} off its own curve");
    }
}

/// No reading of the curve finds a point nearer.
#[test]
fn nothing_is_nearer_than_the_nearest_point() {
    let c = coil(300);
    for k in 0..200 {
        let (a, r) = (0.37 * f64::from(k), 0.02 * f64::from(k % 97));
        let p = Point3::new(r * a.cos(), r * a.sin(), 0.001 * f64::from(k));
        for (lo, hi) in [(0.0, 1.0), (0.2, 0.7)] {
            let t = closest_point_in_window(&c, &p, lo, hi);
            assert!((lo..=hi).contains(&t));
            let off = c.point_at(t).distance_to(&p);
            for s in 0..=20_000 {
                let s = lo + (hi - lo) * f64::from(s) / 20_000.0;
                let read = c.point_at(s).distance_to(&p);
                assert!(
                    off <= read + 1.0e-12,
                    "{k} in {lo}..{hi}: {off} at {t}, but {read} at {s}"
                );
            }
        }
    }
}
