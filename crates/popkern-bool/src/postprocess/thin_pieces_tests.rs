use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind};

use super::*;

/// A unit cube and a slab `thickness` wide glued at the cube's corner
/// (1, 1, 1): one general body, two shells touching at a vertex.
fn cube_and_slab_at_a_corner(thickness: f64) -> BRep {
    let tol = Tolerance::default();
    let mut body = BRep::unit_cube(tol).expect("cube");
    let pts = [
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(2.0, 1.0, 1.0),
        Point3::new(2.0, 1.0 + thickness, 1.0),
        Point3::new(1.0, 1.0 + thickness, 1.0),
    ];
    let slab = BRep::prism(&pts, Vec3::new(0.0, 0.0, 1.0), 1.0, tol).expect("slab");
    body.append_body(&slab);
    let corner: Vec<_> = body
        .vertices
        .iter()
        .filter(|(_, v)| v.position.distance_to(&Point3::new(1.0, 1.0, 1.0)) < 1e-12)
        .map(|(h, _)| h)
        .collect();
    body.glue_vertices(corner[0], corner[1]).expect("glue");
    assert_eq!(body.body_kind(), BodyKind::General);
    body
}

/// A slab under the tolerance touching the cube at a vertex has no
/// inside: it goes, the cube stays whole and valid, and the drop is
/// recorded where the slab was.
#[test]
fn a_shell_under_the_tolerance_touching_at_a_vertex_is_dropped() {
    let tol = Tolerance::default();
    let decisions = popkern_core::decision::Recording::start();
    let served = drop_thin_shells(cube_and_slab_at_a_corner(0.5 * tol.linear()), &tol);
    assert_eq!(served.faces.len(), 6);
    assert_eq!(served.body_kind(), BodyKind::Solid);
    let errors = served.validate_all();
    assert!(errors.is_empty(), "{errors:?}");
    let events = crate::decision::BoolDecision::sub_tolerance(&decisions.log());
    let vanished: Vec<_> = events
        .iter()
        .filter(|e| e.kind == SubToleranceKind::PieceVanished)
        .collect();
    assert_eq!(vanished.len(), 1);
    assert!(vanished[0].location.x >= 1.0 - 1e-9 && vanished[0].measured_width <= tol.linear());
}

/// A slab with an inside stays (control): the body comes back as it was.
#[test]
fn a_shell_with_an_inside_is_kept() {
    let tol = Tolerance::default();
    let served = drop_thin_shells(cube_and_slab_at_a_corner(0.25), &tol);
    assert_eq!(served.faces.len(), 12);
}
