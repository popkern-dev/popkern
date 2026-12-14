use super::*;
use popkern_core::geometry::{CurveGeometry, Vec3};

/// A cylinder of radius `r` along y, its top line at height `h` under the
/// plane z = 0 (over it where negative).
fn cylinder(r: f64, h: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, -r - h),
        axis: Vec3::new(0.0, 1.0, 0.0),
        radius: r,
    }
}

fn plane(normal: Vec3) -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal,
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: normal.cross(&Vec3::new(1.0, 0.0, 0.0)),
    }
}

fn along(d: Vec3) -> CurveOnEdge {
    CurveOnEdge {
        geometry: CurveGeometry::Line {
            origin: Point3::new(0.0, 0.0, 0.0),
            direction: d,
        },
        t_start: 0.0,
        t_end: 1.0,
    }
}

/// Two surfaces tangent at the node with relative curvature 1/r: read from
/// 2√(εr) out.
#[test]
fn an_arm_of_a_touch_is_read_past_the_touchs_width() {
    let (r, linear) = (1e-3, 1e-6);
    let far = along(Vec3::new(5e-4, 0.0, 0.0));
    let flat = plane(Vec3::new(0.0, 0.0, 1.0));
    let d = bearing_distance(
        &far,
        Point3::new(0.0, 0.0, 0.0),
        (&flat, &cylinder(r, 0.0)),
        linear,
    )
    .expect("near tangent");
    let width = 2.0 * (linear * r).sqrt();
    assert!((d / width - 1.0).abs() < 0.1, "{d:e} against {width:e}");
}

#[test]
fn a_plain_crossing_has_no_zone() {
    let (flat, wall) = (
        plane(Vec3::new(0.0, 0.0, 1.0)),
        plane(Vec3::new(0.0, 1.0, 0.0)),
    );
    let edge = along(Vec3::new(1.0, 0.0, 0.0));
    let node = Point3::new(0.0, 0.0, 0.0);
    assert_eq!(bearing_distance(&edge, node, (&flat, &wall), 1e-6), None);
}
