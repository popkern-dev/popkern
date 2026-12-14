//! A ball's face with a hole: its outer loop, the seam between the poles,
//! has no winding, and the hole's says whether the flag is the face's own
//! (generated corpus TB-V 16376, PK-1397).

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::{SurfaceGeometry, Transform3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

#[test]
fn a_balls_hole_tells_its_flag() {
    let tol = Tolerance::default();
    let ball = BRep::sphere(1.0, tol).unwrap();
    // A square pocket in the side away from the ball's seam.
    let peg = BRep::unit_cube(tol)
        .unwrap()
        .transform(&Transform3::translation(-0.5, -0.5, -0.5))
        .unwrap()
        .transform(&Transform3::scale_uniform(0.3))
        .unwrap()
        .transform(&Transform3::translation(-1.0, 0.0, 0.1))
        .unwrap();
    let mut body = boolean(BoolOperation::Subtraction, ball, peg, tol, None).unwrap();
    assert!(body.validate_all().is_empty());
    let face = body
        .faces
        .iter()
        .find(|(_, f)| {
            f.surface
                .as_ref()
                .is_some_and(|s| matches!(s.geometry, SurfaceGeometry::Sphere { .. }))
        })
        .map(|(h, _)| h)
        .unwrap();
    assert_eq!(body.faces[face].inner_loops.len(), 1);
    let verdict = |b: &BRep| {
        b.audit_winding_honesty()
            .into_iter()
            .find(|v| v.face == face)
            .map(|v| (v.honest, v.reason))
            .unwrap()
    };
    assert_eq!(verdict(&body), (Some(true), "hole-witness"));
    let surface = body
        .face_mut(face)
        .and_then(|f| f.surface.as_mut())
        .unwrap();
    surface.orientation = !surface.orientation;
    assert_eq!(verdict(&body), (Some(false), "hole-witness"));
    // Reconciled, the flag comes back.
    assert_eq!(body.reconcile_orientation_flags(), 1);
    assert!(body.validate_all().is_empty());
}
