//! Every face a shell or an offset serves says where it came from
//! (PK-1426): the skin left standing is the body's own, the skin made
//! beside it comes from the same faces, and a wall comes from the edge of
//! the opening it closes.

use std::collections::HashSet;

use popkern_core::precision::EntityHandle;
use popkern_core::topology::entity_history::Origin;
use popkern_core::topology::{BRep, FaceHandle};
use popkern_shell::{ShellDirection, ShellOptions, offset::offset_solid, shell};

struct Faces {
    /// The body's faces that go on in the result.
    kept: Vec<EntityHandle>,
    /// What the new faces were made from.
    made: Vec<EntityHandle>,
}

fn faces(what: &str, input: &BRep, result: &BRep) -> Faces {
    let unstated = result.unstated(&[input]);
    assert!(unstated.is_empty(), "{what}: unstated {unstated:?}");
    let mut out = Faces {
        kept: Vec::new(),
        made: Vec::new(),
    };
    for face in result.faces.keys() {
        match result.origin(face.into()) {
            Origin::Piece(of) => out.kept.extend(of.iter().map(|s| s.entity)),
            Origin::From(of) => out.made.extend(of.iter().map(|s| s.entity)),
            other => panic!("{what}: {face:?} is {other:?}"),
        }
    }
    out
}

fn set(of: impl IntoIterator<Item = EntityHandle>) -> HashSet<EntityHandle> {
    of.into_iter().collect()
}

#[test]
fn a_shells_inside_comes_from_its_outside() {
    let cube = BRep::unit_cube().expect("cube");
    let options = ShellOptions::default();
    let hollow = shell(&cube, 0.1, ShellDirection::Inward, &[], &[], &options, None);
    let got = faces("hollow", &cube, &hollow.expect("shells").brep);
    let all = set(cube.faces.keys().map(Into::into));
    assert_eq!((got.kept.len(), set(got.kept)), (6, all.clone()));
    assert_eq!((got.made.len(), set(got.made)), (6, all));
}

#[test]
fn an_opening_leaves_walls_from_its_edges() {
    let cube = BRep::unit_cube().expect("cube");
    let open: FaceHandle = cube.faces.keys().next().expect("a face");
    let options = ShellOptions::default();
    let shelled = shell(
        &cube,
        0.1,
        ShellDirection::Inward,
        &[open],
        &[],
        &options,
        None,
    );
    let got = faces("open", &cube, &shelled.expect("shells").brep);
    let rest = set(cube.faces.keys().filter(|&f| f != open).map(Into::into));
    let on_open = |e| {
        cube.edge_fins(e)
            .iter()
            .any(|&h| cube.fin_face(h) == Some(open))
    };
    let rim = set(cube.edges.keys().filter(|&e| on_open(e)).map(Into::into));
    assert_eq!(set(got.kept), rest);
    assert_eq!(set(got.made), &rest | &rim);
}

#[test]
fn an_offset_solid_is_the_same_faces_moved() {
    let cube = BRep::unit_cube().expect("cube");
    for distance in [0.1, -0.1] {
        let moved = offset_solid(&cube, distance, &ShellOptions::default()).expect("offsets");
        let got = faces("offset", &cube, &moved.brep);
        assert_eq!(got.kept.len(), 6);
        assert_eq!(set(got.kept), set(cube.faces.keys().map(Into::into)));
    }
}
