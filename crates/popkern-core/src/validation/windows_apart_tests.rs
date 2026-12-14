use super::*;
use crate::geometry::Point3;
use crate::geometry::Vec3;

fn ball(x: f64) -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center: Point3::new(x, 0.0, 0.0),
        radius: 1.0,
        axis: Vec3::new(0.0, 0.0, 1.0),
    }
}

const WHOLE: Window = ((0.0, std::f64::consts::TAU), (0.0, std::f64::consts::PI));

#[test]
fn balls_apart_are_proved_so_and_touching_ones_are_not() {
    assert!(windows_apart(
        (&ball(0.0), WHOLE),
        (&ball(2.3), WHOLE),
        4e-6
    ));
    assert!(!windows_apart(
        (&ball(0.0), WHOLE),
        (&ball(2.0), WHOLE),
        4e-6
    ));
    assert!(!windows_apart(
        (&ball(0.0), WHOLE),
        (&ball(1.5), WHOLE),
        4e-6
    ));
}

#[test]
fn a_window_box_holds_every_point_of_its_window() {
    let s = ball(0.3);
    let b = window_box(&s, WHOLE).expect("bounded");
    assert!(b.min.x <= -0.7 && b.max.x >= 1.3);
    assert!(b.min.z <= -1.0 && b.max.z >= 1.0);
    let open = ((f64::NEG_INFINITY, f64::INFINITY), (0.0, 1.0));
    assert!(window_box(&s, open).is_none());
}
