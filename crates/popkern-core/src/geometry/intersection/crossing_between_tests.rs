use super::*;
use crate::geometry::Vec3;
use crate::geometry::curve::CurveEval;
use popkern_math::roots::half_chord;

fn rod(axis: Vec3, radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis,
        radius,
    }
}

/// Two crossed rods, the thinner `r` through one of radius 1: a point of
/// their saddle at an angle round the thin one.
fn on_saddle(r: f64, angle: f64) -> Point3 {
    let (y, x) = (r * angle.sin(), r * angle.cos());
    Point3::new(x, y, half_chord(1.0, x).expect("inside"))
}

/// The curve follows the saddle between two of its places, whichever way
/// they are named, in few points and to well within the tolerance.
#[test]
fn a_saddle_is_followed_from_place_to_place() {
    let (thick, thin) = (
        rod(Vec3::new(0.0, 1.0, 0.0), 1.0),
        rod(Vec3::new(0.0, 0.0, 1.0), 0.6),
    );
    let ends = [on_saddle(0.6, 0.2), on_saddle(0.6, 1.7)];
    for (surfaces, places) in [
        ((&thick, &thin), ends),
        ((&thin, &thick), ends),
        ((&thick, &thin), [ends[1], ends[0]]),
    ] {
        let tolerance = Tolerance::default();
        let curve = crossing_between(surfaces, places, 1.0e-7, &tolerance).expect("followed");
        let c = &curve.curve_3d;
        let (t0, t1) = c.parameter_range();
        for (t, place) in [(t0, places[0]), (t1, places[1])] {
            assert!(c.point_at(t).distance_to(&place) < 1.0e-8);
        }
        for k in 0..=500 {
            let p = c.point_at(t0 + (t1 - t0) * f64::from(k) / 500.0);
            let off = (p.x.hypot(p.z) - 1.0)
                .abs()
                .max((p.x.hypot(p.y) - 0.6).abs());
            assert!(off < 1.0e-8, "{off:e} off at {k}");
            assert!(p.z > 0.0, "the near branch");
        }
        assert!(c.control_points.len() < 400, "{}", c.control_points.len());
    }
}

/// A place the curve does not pass is named, and how far by.
#[test]
fn a_place_off_the_curve_is_named() {
    let (thick, thin) = (
        rod(Vec3::new(0.0, 1.0, 0.0), 1.0),
        rod(Vec3::new(0.0, 0.0, 1.0), 0.6),
    );
    let aside = on_saddle(0.6, 1.7) + Vec3::new(0.0, 0.01, 0.0);
    let places = [on_saddle(0.6, 0.2), aside];
    match crossing_between((&thick, &thin), places, 1.0e-7, &Tolerance::default()) {
        Err(NotBetween::Misses { place, off }) => assert!(place == aside && off > 1.0e-3),
        other => panic!("{:?}", other.map(|c| c.account)),
    }
    let apart = rod(Vec3::new(0.0, 1.0, 0.0), 0.2);
    let none = crossing_between((&thin, &apart), places, 1.0e-7, &Tolerance::default());
    assert!(none.is_err());
}

/// Two rods as wide as a hundredth more than each other, their axes a little
/// apart, cross at a small angle: a place 1e-7 off both is much farther from
/// their crossing, and the curve is still followed to beside it. A place
/// farther from them than was said is still a miss.
#[test]
fn a_place_beside_a_shallow_crossing_is_reached() {
    let (r, apart, wide) = (0.6, 0.01, 0.601);
    let tilted = Vec3::new(0.02, 0.0, 1.0).normalized().expect("a direction");
    let one = rod(Vec3::new(0.0, 0.0, 1.0), r);
    let other = SurfaceGeometry::Cylinder {
        origin: Point3::new(apart, 0.0, 0.0),
        axis: tilted,
        radius: wide,
    };
    let tolerance = Tolerance::default();
    // On the first rod, where the second's surface passes.
    let place = |angle: f64| {
        let at = |z: f64| Point3::new(r * angle.cos(), r * angle.sin(), z);
        let off = |z: f64| {
            let way = at(z) - Point3::new(apart, 0.0, 0.0);
            way.cross(&tilted).length() - wide
        };
        let (mut low, mut high) = (-1.0, 1.0);
        assert!(off(low) * off(high) < 0.0);
        for _ in 0..80 {
            let middle = 0.5 * (low + high);
            if off(low) * off(middle) <= 0.0 {
                high = middle;
            } else {
                low = middle;
            }
        }
        at(low)
    };
    // Along the first rod it leaves the second at one in fifty at the most.
    let slid = |p: Point3, by: f64| Point3::new(p.x, p.y, p.z + by);
    let ends = [slid(place(0.3), 4.0e-6), place(1.0)];
    let curve = crossing_between((&one, &other), ends, 1.0e-7, &tolerance).expect("followed");
    let c = &curve.curve_3d;
    let start = c.point_at(c.parameter_range().0);
    assert!(start.distance_to(&ends[0]) <= 5.0e-6);
    let far = [slid(place(0.3), 1.0e-4), place(1.0)];
    assert!(crossing_between((&one, &other), far, 1.0e-7, &tolerance).is_err());
}
