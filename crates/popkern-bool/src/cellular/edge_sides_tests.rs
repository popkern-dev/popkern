//! Tests for the sides of built edges.

use super::*;
use popkern_core::constructors::builder::BRepBuilder;

/// One triangle wired on three edges: its other sides are free.
fn lone_triangle() -> BRepBuilder {
    let mut builder = BRepBuilder::new();
    let solid = builder.add_solid();
    let shell = builder.add_shell(solid);
    let corners = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]
        .map(|[x, y]| builder.add_vertex(Point3::new(x, y, 0.0)));
    let ring: Vec<HalfEdgeHandle> = (0..3)
        .map(|k| builder.add_edge(corners[k], corners[(k + 1) % 3]).1)
        .collect();
    let face = builder.add_face(shell);
    builder.add_loop(&ring, face).expect("a loop");
    builder
}

#[test]
fn a_side_is_given_out_once() {
    let mut builder = BRepBuilder::new();
    let a = builder.add_vertex(Point3::new(0.0, 0.0, 0.0));
    let b = builder.add_vertex(Point3::new(2.0, 0.0, 0.0));
    let (_, forward, back) = builder.add_edge(a, b);
    let mut sides = EdgeSides::default();
    sides.add(7, (forward, back));
    assert_eq!(sides.of(7, true), Some(forward));
    assert_eq!(sides.of(7, false), Some(back));
    assert_eq!(sides.of(8, true), None);
    let body = builder.brep();
    assert!(sides.take(body, forward).is_ok());
    assert!(sides.take(body, back).is_ok());
    match sides.take(body, forward) {
        Err(BoolError::UnmatchedSide { fault, at }) => {
            assert_eq!(fault, SideFault::TakenTwice);
            assert!(at.distance_to(&Point3::new(1.0, 0.0, 0.0)) < 1e-12);
        }
        other => panic!("{other:?}"),
    }
}

/// A free side is a missing face in a solid, and the boundary of a sheet.
#[test]
fn a_side_left_over_is_named_unless_the_result_is_open() {
    match settle(&mut lone_triangle(), false) {
        Err(BoolError::UnmatchedSide { fault, .. }) => assert_eq!(fault, SideFault::LeftOver),
        other => panic!("{other:?}"),
    }
    let mut open = lone_triangle();
    assert!(settle(&mut open, true).is_ok());
    let body = open.brep();
    assert_eq!((body.half_edges.len(), body.edges.len()), (3, 3));
}

#[test]
fn an_edge_nobody_needed_goes() {
    let mut builder = lone_triangle();
    let a = builder.add_vertex(Point3::new(5.0, 0.0, 0.0));
    let b = builder.add_vertex(Point3::new(6.0, 0.0, 0.0));
    builder.add_edge(a, b);
    assert!(settle(&mut builder, true).is_ok());
    let body = builder.brep();
    assert_eq!((body.vertices.len(), body.edges.len()), (3, 3));
}
