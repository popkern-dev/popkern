// Structural lint marker: this file is test code, included via #[path] under #[cfg(test)].

//! What the glues, welds and contractions say of what they join.

use super::*;
use crate::geometry::transform::Transform3;
use crate::topology::{FaceHandle, VertexHandle};

/// A cube, a cube standing on it, and both in one body begun as a new
/// operation on the two.
fn stacked() -> (BRep, BRep, BRep) {
    let below = BRep::unit_cube().expect("cube");
    let above = BRep::unit_cube()
        .and_then(|c| c.transform(&Transform3::translation(0.0, 0.0, 1.0)))
        .expect("cube");
    let mut both = below.clone();
    both.begin_history();
    both.append_body(&above);
    (below, above, both)
}

fn at_one(body: &BRep, v: VertexHandle) -> bool {
    (body.vertices[v].position.z - 1.0).abs() < 1e-12
}

/// How many entities of the result are pieces of more than one source.
fn joined(history: &EntityHistory, of_kind: fn(&EntityHandle) -> bool) -> usize {
    let two = |o: &Origin| matches!(o, Origin::Piece(of) if of.len() == 2);
    let counted = history.origins.iter();
    counted.filter(|(e, o)| of_kind(e) && two(o)).count()
}

#[test]
fn glued_entities_are_pieces_of_both_and_come_apart_as_pieces_of_both() {
    let (below, above, mut body) = stacked();
    let low: Vec<_> = body.vertices.keys().filter(|&v| at_one(&body, v)).collect();
    for (i, &keep) in low.iter().enumerate() {
        for &gone in &low[i + 1..] {
            let place = |v| body.vertices.get(v).map(|v| v.position);
            if let (Some(a), Some(b)) = (place(keep), place(gone))
                && a.distance_to(&b) < 1e-12
            {
                body.glue_vertices(keep, gone).expect("glue");
            }
        }
    }
    let history = body.history_of(&[&below, &above]);
    assert_eq!(
        joined(&history, |e| matches!(e, EntityHandle::Vertex(_))),
        4
    );
    let flat = |f: &FaceHandle| {
        let corners = body.face_outer_loop_positions(*f);
        corners.iter().all(|p| (p.z - 1.0).abs() < 1e-12)
    };
    let caps: Vec<FaceHandle> = body.faces.keys().filter(flat).collect();
    let [keep, gone] = caps[..] else {
        panic!("two faces between the cubes: {caps:?}");
    };
    body.glue_faces(keep, gone).expect("faces");
    let history = body.history_of(&[&below, &above]);
    assert!(history.unstated.is_empty() && history.deleted.is_empty());
    assert_eq!(joined(&history, |e| matches!(e, EntityHandle::Edge(_))), 4);
    assert_eq!(joined(&history, |e| matches!(e, EntityHandle::Face(_))), 1);
    let twin = body.unglue_face(keep).expect("unglue");
    assert_eq!(body.origin(twin.into()), body.origin(keep.into()));
}

#[test]
fn a_welded_pair_is_a_piece_of_both() {
    let (below, above, mut body) = stacked();
    let mut top = body.vertices.keys().filter(|&v| at_one(&body, v));
    let (a, b) = (top.next().expect("a"), top.next().expect("b"));
    body.weld_vertex_pair(a, b).expect("weld");
    assert!(matches!(body.origin(a.into()), Origin::Piece(of) if of.len() == 2));
    let history = body.history_of(&[&below, &above]);
    assert!(history.deleted.is_empty());
}

#[test]
fn a_contracted_edge_leaves_a_vertex_of_both_ends() {
    let before = BRep::unit_cube().expect("cube");
    let mut work = before.clone();
    work.begin_history();
    let fin = work.half_edges.keys().next().expect("fin");
    let edge = work.half_edges[fin].edge;
    let made = work.kve(fin).expect("kve");
    assert!(matches!(work.origin(made.vertex.into()), Origin::Piece(of) if of.len() == 2));
    assert_eq!(work.history_of(&[&before]).deleted, vec![(0, edge.into())]);
}
