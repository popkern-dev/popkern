//! The crossing stretch: `radius / sin θ` across a transversal
//! crossing, the touch patch at a graze, bounded where the edge lies
//! in the surface.

use super::{along_stretch, between_crossings};
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{Point3, Vec3};

const RADIUS: f64 = 1e-6;

fn plane() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

fn line(origin: Point3, direction: Vec3) -> CurveGeometry {
    CurveGeometry::Line { origin, direction }
}

#[test]
fn a_transversal_crossing_stretches_radius_over_sine() {
    let theta: f64 = 0.5_f64.to_radians();
    let edge = line(
        Point3::new(-1.0, 0.0, -theta.tan()),
        Vec3::new(1.0, 0.0, theta.tan()),
    );
    let s = along_stretch(&edge, (0.0, 2.0), 1.0, &plane(), RADIUS).expect("on the plane");
    let expected = RADIUS / theta.sin();
    assert!((s - expected).abs() < 0.02 * expected, "{s} vs {expected}");
}

#[test]
fn a_graze_stretches_over_the_touch_patch() {
    // A line touching a unit cylinder's side: within the radius over
    // half-length sqrt(2 radius R).
    let cylinder = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
    };
    let edge = line(Point3::new(-1.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let s = along_stretch(&edge, (0.0, 2.0), 1.0, &cylinder, RADIUS).expect("on the cylinder");
    let expected = (2.0 * RADIUS).sqrt();
    assert!((s - expected).abs() < 0.02 * expected, "{s} vs {expected}");
}

#[test]
fn an_edge_lying_in_the_surface_is_bounded_by_its_patch() {
    let edge = line(Point3::new(-1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let s = along_stretch(&edge, (0.0, 2.0), 1.0, &plane(), RADIUS).expect("on the plane");
    let limit = (2.0 * RADIUS * 2.0).sqrt();
    assert!(
        s <= limit * (1.0 + 1e-9) && s > 0.5 * limit,
        "{s} vs {limit}"
    );
}

#[test]
fn a_point_past_the_radius_has_no_stretch() {
    let edge = line(Point3::new(-1.0, 0.0, 1e-3), Vec3::new(1.0, 0.0, 0.0));
    assert!(along_stretch(&edge, (0.0, 2.0), 1.0, &plane(), RADIUS).is_none());
}

/// Two crossings 8e-5 apart: each reaches short of their middle, so
/// their reaches never meet; a record's end 1e-5 beyond the first
/// reaches it and stops short of the middle; one crossing alone bounds
/// nothing.
#[test]
fn a_stretch_stops_short_of_the_middle_between_two_crossings() {
    let r = 5e-7;
    let first = Point3::new(0.0, 0.0, 0.0);
    let second = Point3::new(8e-5, 0.0, 0.0);
    let crossings = [first, second];
    let own = between_crossings(&crossings, &first, r);
    assert!((own - (4e-5 - r)).abs() < 1e-15, "{own}");
    let other = between_crossings(&crossings, &second, r);
    assert!(own + other < first.distance_to(&second));
    let end = Point3::new(-1e-5, 0.0, 0.0);
    let reach = between_crossings(&crossings, &end, 2e-6);
    assert!(reach > 1e-5 && reach < 5e-5, "{reach}");
    assert!(between_crossings(&[first], &end, r).is_infinite());
    // A duplicate of one crossing within the radius is that crossing.
    let twin = Point3::new(1e-7, 0.0, 0.0);
    assert!(between_crossings(&[first, twin], &first, r).is_infinite());
}
