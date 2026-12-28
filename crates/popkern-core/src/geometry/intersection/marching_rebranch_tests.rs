//! Samples past a chart's end: across a pole, and past a clamped closure.

use super::*;
use crate::geometry::Vec3;
use crate::geometry::intersection::degeneracy::RobustDegeneracyHandler;
use crate::geometry::intersection::marching::{MarchEnd, march_one_direction};

const TAU: f64 = std::f64::consts::TAU;
const PI: f64 = std::f64::consts::PI;

fn ball() -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: Vec3::new(0.0, 0.0, 1.0),
    }
}

/// A march over a ball's pole never turns back. A step landing past the
/// pole read the normal of the chart's far side, pointing inward, and the
/// trace reversed until a step happened to land on the near one.
#[test]
fn a_march_crossing_a_pole_does_not_turn_back() {
    let tol = Tolerance::default();
    let sphere = ball();
    let radius = 0.3;
    for miss in [1e-7, 1e-5, 1e-4, 1e-3, 5e-3, 2e-2] {
        // A rod whose side passes `miss` from the ball's axis.
        let rod = SurfaceGeometry::Cylinder {
            origin: Point3::new(radius + miss, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius,
        };
        let x = radius + miss + radius;
        let start = Point3::new(x, 0.0, (1.0 - x * x).sqrt());
        let (a, b) = (
            rod.closest_point(&start).unwrap(),
            sphere.closest_point(&start).unwrap(),
        );
        let start = MarchSample {
            point: start,
            u1: a.0,
            v1: a.1,
            u2: b.0,
            v2: b.1,
        };
        let (samples, end) = march_one_direction(
            &rod,
            (0.0, TAU),
            (-2.0, 2.0),
            &sphere,
            (0.0, TAU),
            (0.0, PI),
            &start,
            1.0,
            &tol,
            &RobustDegeneracyHandler,
        );
        assert!(end == MarchEnd::Closed, "miss {miss}: the loop closes");
        for w in samples.windows(3) {
            let (p, q) = (w[1].point - w[0].point, w[2].point - w[1].point);
            assert!(
                p.dot(&q) > 0.0,
                "miss {miss}: the march turned back at {:?}",
                w[1].point
            );
        }
        for s in &samples {
            assert!((0.0..=PI).contains(&s.v2), "miss {miss}: v {}", s.v2);
        }
    }
}

/// A sample solved past a clamped chart's closure, on the end span
/// carried on, leaves with parameters that name its point: wrapped alone
/// they name another.
#[test]
fn a_sample_past_a_clamped_closure_keeps_its_point() {
    let tol = Tolerance::default();
    let clamped = SurfaceGeometry::Nurbs(ball().to_nurbs());
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let ((u0, u1), (v0, v1)) = clamped.parameter_range();
    let v = v0 + 0.03 * (v1 - v0);
    for past in [0.3, 0.6, 1.4] {
        let u = u1 + past * (u1 - u0);
        let point = clamped.point_at(u, v);
        let wrapped = clamped.point_at(u0 + (u - u0).rem_euclid(u1 - u0), v);
        assert!(
            wrapped.distance_to(&point) > 10.0 * tol.linear(),
            "past {past}: wrapping alone holds the point"
        );
        let mut sample = MarchSample {
            point,
            u1: point.x,
            v1: point.y,
            u2: u,
            v2: v,
        };
        // The plane's chart is unbounded here: its parameters stand.
        let wide = (-10.0, 10.0);
        let mut cache = Vec::new();
        let kept = rebranch_out_of_window(
            &plane,
            wide,
            wide,
            &clamped,
            (u0, u1),
            (v0, v1),
            &march_periods(&plane, &clamped),
            &mut sample,
            &tol,
            &mut cache,
        );
        assert!(kept, "past {past}");
        let named = clamped.point_at(sample.u2, sample.v2);
        assert!(
            (u0..=u1).contains(&sample.u2) && named.distance_to(&point) <= tol.linear(),
            "past {past}: ({}, {}) is {:.2e} off",
            sample.u2,
            sample.v2,
            named.distance_to(&point)
        );
    }
}

/// A seed a little past a clamped closure is named on the chart where it
/// lies: beside the pole the place its parameters wrap to is another. One
/// off the surface keeps what it was given.
#[test]
fn a_seed_past_a_clamped_closure_is_named_where_it_lies() {
    let linear = Tolerance::default().linear();
    let clamped = SurfaceGeometry::Nurbs(ball().to_nurbs());
    let ((u0, u1), (v0, v1)) = clamped.parameter_range();
    let v = v0 + 0.0136 * (v1 - v0);
    for past in [0.05, 0.233, 0.4] {
        let point = clamped.point_at(u0 - past * (u1 - u0), v);
        let wrapped = (u1 - past * (u1 - u0), v);
        let off = |uv: (f64, f64)| clamped.point_at(uv.0, uv.1).distance_to(&point);
        assert!(off(wrapped) > 10.0 * linear, "{past}: wrapping holds it");
        let named = named_again(&clamped, wrapped, &point, linear);
        assert!(off(named) <= linear, "{past}: {:.2e} off", off(named));
        assert!((u0..=u1).contains(&named.0), "{past}: {named:?}");
        let above = point + (point - Point3::new(0.0, 0.0, 0.0)) * 0.1;
        assert_eq!(named_again(&clamped, wrapped, &above, linear), wrapped);
    }
}
