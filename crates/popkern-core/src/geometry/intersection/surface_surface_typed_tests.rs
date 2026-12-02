//! The typed intersection's curves are the untyped intersection's, bit
//! for bit, less the touch bands: contacts are reported beside them
//! (PK-1126, the plan's S2 exit), and a touch is a contact, never a
//! curve (W3.6).

use super::*;
use crate::geometry::intersection::surface_surface::intersect_surfaces;
use crate::geometry::{Point3, Vec3};
use std::f64::consts::{PI, TAU};

/// A chart window.
type Window = ((f64, f64), (f64, f64));
/// A surface pair, each over its window.
type Case = (SurfaceGeometry, Window, SurfaceGeometry, Window);

#[test]
fn typed_curves_are_the_untyped_curves() {
    let tol = Tolerance::default();
    let sphere = |c: (f64, f64, f64), r: f64| SurfaceGeometry::Sphere {
        center: Point3::new(c.0, c.1, c.2),
        radius: r,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let z_cyl = |x: f64, r: f64| SurfaceGeometry::Cylinder {
        origin: Point3::new(x, 0.0, -12.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: r,
    };
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(-20.0, -20.0, -5.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let torus = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 5.0,
        minor_radius: 3.0,
    };
    let full_sphere = ((0.0, TAU), (0.0, PI));
    let rod = ((0.0, TAU), (0.0, 24.0));
    let sheet = ((0.0, 40.0), (0.0, 40.0));
    // Viviani (crossing), a ball in its band (tangent curve), a ball
    // on a face (touch), a torus crossing a plane, a plain pierce.
    let cases: Vec<Case> = vec![
        (
            z_cyl(5.0, 5.0),
            rod,
            sphere((0.0, 0.0, 0.0), 10.0),
            full_sphere,
        ),
        (
            z_cyl(0.0, 5.0),
            rod,
            sphere((0.0, 0.0, 0.0), 5.0),
            full_sphere,
        ),
        (
            plane.clone(),
            sheet,
            sphere((0.0, 0.0, 0.0), 5.0),
            full_sphere,
        ),
        (plane, sheet, torus, ((0.0, TAU), (0.0, TAU))),
        (
            z_cyl(2.0, 3.0),
            rod,
            sphere((0.0, 0.0, 0.0), 8.0),
            full_sphere,
        ),
    ];
    for (k, (s1, (u1, v1), s2, (u2, v2))) in cases.iter().enumerate() {
        let plain = intersect_surfaces(s1, *u1, *v1, s2, *u2, *v2, &tol).expect("plain");
        let typed =
            intersect_surfaces_typed(s1, *u1, *v1, s2, *u2, *v2, &tol, 20.0).expect("typed");
        assert_eq!(
            format!("{:?}", typed.curves),
            format!("{plain:?}"),
            "case {k}: the typed curves differ"
        );
    }
}

/// A ball resting half a tolerance into a cylinder's top: the raw solver
/// returns the closed curve where the gap is the tolerance, about a
/// millimetre across;
/// the typed entry returns no curve and the touch as a tangent-point
/// contact, under every policy that searches (recorded failing state:
/// before W3.6 the typed curves were the raw ones, the ring kept).
#[test]
fn a_touch_is_a_contact_never_a_curve() {
    use crate::geometry::intersection::contact_classify::SurfaceContactKind;
    let tol = Tolerance::default();
    let floor = SurfaceGeometry::Cylinder {
        origin: Point3::new(-3.0, 0.0, -1.0),
        axis: Vec3::new(1.0, 0.0, 0.0),
        radius: 1.0,
    };
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 1.0 - 0.5 * tol.linear()),
        radius: 1.0,
        axis: Vec3::new(1.0, 0.0, 0.0),
    };
    let w_floor = ((0.0, TAU), (0.0, 6.0));
    let w_ball = ((0.0, TAU), (-0.5 * PI, 0.5 * PI));
    let raw = intersect_surfaces(
        &floor, w_floor.0, w_floor.1, &ball, w_ball.0, w_ball.1, &tol,
    )
    .expect("raw");
    assert!(
        !raw.intersections.is_empty(),
        "the raw solver returns the tolerance ring"
    );
    for policy in [
        ContactSearchPolicy::Always,
        ContactSearchPolicy::WhereNoCurve,
    ] {
        let typed = intersect_surfaces_typed_with(
            (&floor, w_floor),
            (&ball, w_ball),
            &tol,
            TypedIntersectionOptions {
                seeds: &[],
                extent: 10.0,
                contacts: policy,
            },
        )
        .expect("typed");
        assert!(
            typed.curves.intersections.is_empty(),
            "{policy:?}: the ring is the touch, no curve"
        );
        let found = typed.contacts.expect("searched");
        assert!(
            found.contacts.iter().any(|c| matches!(
                c.classification.kind,
                SurfaceContactKind::TangentPoint { .. }
            ) && c.point.distance_to(&Point3::new(0.0, 0.0, 0.0))
                < 1e-4),
            "{policy:?}: the touch at the origin is a contact: {:?}",
            found.contacts
        );
    }
    let silent = intersect_surfaces_typed_with(
        (&floor, w_floor),
        (&ball, w_ball),
        &tol,
        TypedIntersectionOptions {
            seeds: &[],
            extent: 10.0,
            contacts: ContactSearchPolicy::Never,
        },
    )
    .expect("typed");
    assert!(silent.contacts.is_none() && silent.curves.intersections.is_empty());
}

/// Two balls of radius 5 overlapping one tolerance deep: the lens is a
/// secant, its rim kept as a curve, and its middle, where the gap's
/// critical point lies one tolerance in, is no touch (recorded failing
/// state: with the rim rule removed the Always search reports it as a
/// tangent-point contact beside the rim, and the scripted thin lens's
/// common declined non-manifold).
#[test]
fn a_lens_rim_kept_as_a_curve_has_no_touch_inside() {
    use crate::geometry::intersection::contact_classify::SurfaceContactKind;
    let tol = Tolerance::default();
    let ball = |x: f64| SurfaceGeometry::Sphere {
        center: Point3::new(x, 0.0, 0.0),
        radius: 5.0,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let (a, b) = (ball(0.0), ball(10.0 - tol.linear()));
    let w = ((0.0, TAU), (-0.5 * PI, 0.5 * PI));
    let typed = intersect_surfaces_typed_with(
        (&a, w),
        (&b, w),
        &tol,
        TypedIntersectionOptions {
            seeds: &[],
            extent: 20.0,
            contacts: ContactSearchPolicy::Always,
        },
    )
    .expect("typed");
    assert!(
        !typed.curves.intersections.is_empty(),
        "the rim of a lens a tolerance deep is a curve"
    );
    let found = typed.contacts.expect("searched");
    assert!(
        !found.contacts.iter().any(|c| matches!(
            c.classification.kind,
            SurfaceContactKind::TangentPoint { .. }
        )),
        "the lens's middle is no touch: {:?}",
        found.contacts
    );
}
