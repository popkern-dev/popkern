use super::*;
use crate::geometry::Point3;
use crate::geometry::transform::Transform3;
use crate::tolerance::Tolerance;
use crate::topology::{BodyKind, VertexHandle};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn at(body: &BRep, p: Point3) -> Vec<VertexHandle> {
    body.vertices
        .iter()
        .filter(|(_, v)| v.position.distance_to(&p) < 1e-12)
        .map(|(h, _)| h)
        .collect()
}

/// Two cubes glued at a corner (one vertex, two fans): taking the
/// second cube's faces out leaves the first a valid solid, the shared
/// vertex kept with its handle and its outgoing on the first cube.
/// `piece_bodies` keeps them one piece, as a general body must.
#[test]
fn a_cube_glued_at_a_corner_comes_out_leaving_the_other_whole() {
    let mut pair = BRep::unit_cube(tol()).expect("cube");
    let other = BRep::unit_cube(tol())
        .and_then(|c| c.transform(&Transform3::translation(1.0, 1.0, 1.0)))
        .expect("cube");
    let first: Vec<FaceHandle> = pair.faces.keys().collect();
    pair.append_body(&other);
    let corner = at(&pair, Point3::new(1.0, 1.0, 1.0));
    pair.glue_vertices(corner[0], corner[1]).expect("glue");
    assert_eq!(pair.body_kind(), BodyKind::General);
    assert_eq!(pair.piece_face_sets().len(), 1);
    let second: Vec<FaceHandle> = pair.faces.keys().filter(|f| !first.contains(f)).collect();
    let rest = pair
        .without_faces_touching_at_vertices(&second)
        .expect("touches at a vertex only");
    assert_eq!(rest.faces.len(), 6);
    assert_eq!(rest.edges.len(), 12);
    assert_eq!(rest.vertices.len(), 8);
    assert!(rest.vertices.contains_key(corner[0]));
    assert_eq!(rest.body_kind(), BodyKind::Solid);
    let errors = rest.validate_all();
    assert!(errors.is_empty(), "{errors:?}");
}

/// A face sharing an edge with a kept face cannot come out alone.
#[test]
fn a_face_sharing_an_edge_declines() {
    let cube = BRep::unit_cube(tol()).expect("cube");
    let one = cube.faces.keys().next().expect("a face");
    assert!(matches!(
        cube.without_faces_touching_at_vertices(&[one]),
        Err(EulerError::NotSplittable { .. })
    ));
}
