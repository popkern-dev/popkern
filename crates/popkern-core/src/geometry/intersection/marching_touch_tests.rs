use super::*;
use crate::geometry::intersection::marching::marching_rules::Holds;
use crate::geometry::intersection::marching::marching_span::Span;

/// A ring lying on a floor touches it along a circle of its great radius.
fn ring_on_floor() -> (SurfaceGeometry, SurfaceGeometry) {
    let ring = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.5),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 2.0,
        minor_radius: 0.5,
    };
    let floor = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    (floor, ring)
}

fn at(angle: f64, radius: f64) -> MarchSample {
    let point = Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0);
    MarchSample {
        u1: point.x,
        v1: point.y,
        u2: angle,
        v2: -std::f64::consts::FRAC_PI_2,
        point,
    }
}

#[test]
fn a_touch_runs_the_way_the_gap_bends_least() {
    let (floor, ring) = ring_on_floor();
    let here = at(0.7, 2.0);
    let found = touch_heading((&floor, &ring), &here, (1.0, None)).expect("a way");
    let round = Vec3::new(-0.7_f64.sin(), 0.7_f64.cos(), 0.0);
    assert!((found.along.dot(&round).abs() - 1.0).abs() < 1e-12);
    // Whichever way it is told, it goes that way.
    for way in [round, round * -1.0] {
        let found = touch_heading((&floor, &ring), &here, (1.0, Some(&way))).expect("a way");
        assert!((found.along - way).length() < 1e-12);
    }
}

/// From a place well off it, the touch is found as settled as a crossing though the gap
/// there is flat: a least gap read as a value would be good to 1e-8 only.
#[test]
fn a_touch_is_found_where_the_gap_stops_falling() {
    let (floor, ring) = ring_on_floor();
    let off = at(0.7, 2.05);
    let along = Vec3::new(-0.7_f64.sin(), 0.7_f64.cos(), 0.0);
    let on = on_touch((&floor, &ring), &off, (&off.point, &along), (1e-8, 1e-8)).expect("found");
    assert!(on.point.distance_to(&at(0.7, 2.0).point) <= 2.0 * SETTLED * 1e-8);
}

/// A ball on a floor touches it in a point: no way on.
#[test]
fn a_point_of_touch_has_no_heading() {
    let (floor, _) = ring_on_floor();
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 1.0),
        radius: 1.0,
        axis: Vec3::new(1.0, 0.0, 0.0),
    };
    let (u2, v2) = ball
        .closest_point(&Point3::new(0.0, 0.0, 0.0))
        .expect("a foot");
    let here = MarchSample {
        u1: 0.0,
        v1: 0.0,
        u2,
        v2,
        point: Point3::new(0.0, 0.0, 0.0),
    };
    assert!(touch_heading((&floor, &ball), &here, (1.0, None)).is_none());
}

/// A step along a touch is judged as one along a crossing is: by the cubic
/// laid over it, whose error is the fourth power of its length.
#[test]
fn a_step_along_a_touch_strays_by_its_cubic() {
    let (floor, ring) = ring_on_floor();
    let holds = Holds::Touching { reach: 1e-8 };
    let (a, b) = (at(0.1, 2.0), at(0.3, 2.0));
    let way = b.point - a.point;
    let heading = |s: &MarchSample| {
        holds
            .heading((&floor, &ring), s, (1.0, Some(&way)))
            .expect("a way")
    };
    let span = Span {
        surfaces: (&floor, &ring),
        holds,
        from: (&a, heading(&a)),
        to: (&b, heading(&b)),
    };
    let off = span.strays().expect("read");
    let known = 0.4_f64.powi(4) / (8.0 * 384.0);
    assert!((off / known - 1.0).abs() < 0.05, "{off:e} for {known:e}");
}
