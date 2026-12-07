use super::super::find_surface_contacts;
use super::*;
use crate::geometry::intersection::contact_classify::ContactScale;
use crate::geometry::{Point3, Vec3};

const SCALE: ContactScale = ContactScale {
    linear: 1e-6,
    extent: 10.0,
};

/// A plane through the origin tilted by `angle` about the x axis.
fn tilted(angle: f64, z: f64) -> SurfaceGeometry {
    use crate::geometry::PortableMath as _;
    let (s, c) = (angle.psin(), angle.pcos());
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, z),
        normal: Vec3::new(0.0, -s, c),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, c, s),
    }
}

const WINDOW: ParamWindow = ((0.0, 10.0), (0.0, 10.0));

/// Two walls at an angle: the gap runs linearly across the window, so the
/// search is not run and nothing is reported. Its failing state is the
/// slotted disc's late cut (`popkern-bool/tests/perf_budget.rs`, 2.08x
/// the first with these pairs searched).
#[test]
fn planes_at_an_angle_have_nothing_to_find() {
    let (a, b) = (tilted(0.0, 0.0), tilted(0.1, 0.0));
    assert!(planes_meet_at_an_angle(&a, WINDOW, &b, SCALE.linear));
    assert_eq!(
        find_surface_contacts(&a, WINDOW, &b, WINDOW, SCALE),
        super::super::ContactSearch::default()
    );
}

/// The control: planes parallel within the tolerance over the window (a
/// tilt of 1e-8 over 10 units is 1e-7 of gap change) still get the full
/// search, which decides coincidence and near misses.
#[test]
fn planes_parallel_within_the_tolerance_are_searched() {
    let (a, b) = (tilted(0.0, 0.0), tilted(1e-8, 5e-6));
    assert!(!planes_meet_at_an_angle(&a, WINDOW, &b, SCALE.linear));
    let cylinder = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
    };
    assert!(!planes_meet_at_an_angle(
        &a,
        WINDOW,
        &cylinder,
        SCALE.linear
    ));
}
