//! A drafted body's faces are the faces it had, tilted or trimmed where
//! they stand (PK-1426).

use std::collections::HashSet;

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::precision::EntityHandle;
use popkern_core::topology::BRep;
use popkern_core::topology::entity_history::Origin;
use popkern_draft::{NeutralReference, draft_face};

#[test]
fn a_drafted_wall_is_the_wall_it_was() {
    let cube = BRep::unit_cube().expect("cube");
    let wall = cube
        .faces
        .keys()
        .find(|&f| {
            let at = cube.face_outer_loop_positions(f);
            at.iter().all(|p| (p.x - at[0].x).abs() < 1e-12)
        })
        .expect("an upright wall");
    let neutral = NeutralReference::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::Z,
    };
    let drafted = draft_face(&cube, wall, 0.1, Vec3::Z, neutral, None).expect("drafts");
    let body = drafted.brep;
    let unstated = body.unstated(&[&cube]);
    assert!(unstated.is_empty(), "unstated {unstated:?}");
    let mut kept: HashSet<EntityHandle> = HashSet::new();
    for face in body.faces.keys() {
        match body.origin(face.into()) {
            Origin::Piece(of) => kept.extend(of.iter().map(|s| s.entity)),
            other => panic!("{face:?} is {other:?}"),
        }
    }
    assert_eq!(kept, cube.faces.keys().map(Into::into).collect());
}
