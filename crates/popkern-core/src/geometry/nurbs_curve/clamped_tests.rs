use super::*;
use crate::geometry::{Point3, PortableMath};

fn periodic_ring(degree: usize, n: usize, weight: impl Fn(usize) -> f64) -> NurbsCurve {
    let count = n + degree;
    NurbsCurve {
        degree,
        knots: (0..count + degree + 1)
            .map(|i| i as f64 - degree as f64)
            .collect(),
        control_points: (0..count)
            .map(|i| {
                let a = std::f64::consts::TAU * (i % n) as f64 / n as f64;
                Point3::new(3.0 * a.pcos(), 2.0 * a.psin(), 0.1 * (i % n) as f64)
            })
            .collect(),
        weights: (0..count).map(|i| weight(i % n)).collect(),
    }
}

#[test]
fn clamping_keeps_every_point_at_its_parameter() {
    for degree in 1..=5 {
        for rational in [false, true] {
            let ring = periodic_ring(
                degree,
                9,
                |i| if rational { 1.0 + 0.2 * i as f64 } else { 1.0 },
            );
            let c = ring.clamped().expect("clamps");
            assert_eq!(c.knots.len(), c.control_points.len() + degree + 1);
            assert_eq!(c.parameter_range(), ring.parameter_range());
            let (t0, t1) = ring.parameter_range();
            for k in 0..=90 {
                let t = t0 + (t1 - t0) * k as f64 / 90.0;
                assert!(c.point_at(t).distance_to(&ring.point_at(t)) < 1e-12);
            }
            let ends = (c.control_points.first(), c.control_points.last());
            let (Some(a), Some(b)) = ends else {
                panic!("control points");
            };
            assert!(a.distance_to(&ring.point_at(t0)) < 1e-12);
            assert!(b.distance_to(&ring.point_at(t1)) < 1e-12);
        }
    }
}

#[test]
fn a_clamped_curve_is_returned_unchanged() {
    let ring = periodic_ring(3, 8, |_| 1.0).clamped().expect("clamps");
    assert_eq!(ring.clamped().expect("clamps"), ring);
}
