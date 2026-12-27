//! Tests for taking away what a construction leaves over.

use super::*;
use crate::constructors::builder::BRepBuilder;
use crate::geometry::Point3;

/// A triangle whose three edges have one side on its loop and one on none.
fn triangle() -> (
    BRepBuilder,
    Vec<(EdgeHandle, HalfEdgeHandle, HalfEdgeHandle)>,
) {
    let mut b = BRepBuilder::new();
    let solid = b.add_solid();
    let shell = b.add_shell(solid);
    let at = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
    let v = at.map(|[x, y]| b.add_vertex(Point3::new(x, y, 0.0)));
    let edges: Vec<_> = (0..3).map(|k| b.add_edge(v[k], v[(k + 1) % 3])).collect();
    let face = b.add_face(shell);
    let ring: Vec<_> = edges.iter().map(|e| e.1).collect();
    b.add_loop(&ring, face).expect("a loop");
    (b, edges)
}

#[test]
fn a_side_no_loop_has_goes_and_leaves_the_edge_free() {
    let (mut b, edges) = triangle();
    let body = b.brep_mut();
    let (edge, kept, spare) = edges[0];
    assert!(matches!(
        body.open_edge_side(kept),
        Err(EulerError::SideInUse { side }) if side == kept
    ));
    body.open_edge_side(spare).expect("opened");
    assert!(body.is_free_edge(edge));
    assert_eq!(body.edges[edge].half_edge, kept);
    assert!(!body.half_edges.contains_key(spare));
    // Nothing left to open there.
    assert!(body.open_edge_side(spare).is_err());
}

#[test]
fn a_loose_edge_goes_with_its_vertices_and_one_in_use_stays() {
    let (mut b, edges) = triangle();
    let far = [5.0, 6.0].map(|x| b.add_vertex(Point3::new(x, 0.0, 0.0)));
    let (loose, _, _) = b.add_edge(far[0], far[1]);
    let body = b.brep_mut();
    assert!(body.drop_loose_edge(edges[0].0).is_err());
    assert_eq!(body.drop_loose_vertices(), 0);
    body.drop_loose_edge(loose).expect("dropped");
    assert_eq!(body.drop_loose_vertices(), 2);
    assert_eq!((body.vertices.len(), body.edges.len()), (3, 3));
}

#[test]
fn only_a_hole_can_be_made_the_outer_loop() {
    let (mut b, edges) = triangle();
    let body = b.brep_mut();
    let outer = body.half_edges[edges[0].1].loop_;
    let face = body.loops[outer].face;
    assert!(body.make_loop_outer(face, outer).is_err());
    let hole = body
        .loops
        .insert(crate::topology::Loop::new(edges[0].1, face));
    body.faces.at(face).inner_loops.push(hole);
    body.make_loop_outer(face, hole).expect("swapped");
    let data = &body.faces[face];
    assert_eq!(
        (data.outer_loop, &data.inner_loops[..]),
        (hole, &[outer][..])
    );
}
