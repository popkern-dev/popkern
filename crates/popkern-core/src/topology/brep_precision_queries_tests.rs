use crate::precision::EntityHandle;
use crate::tolerance::Tolerance;
use crate::topology::brep::BRep;
use crate::topology::{EdgeHandle, VertexHandle};

// ---------------------------------------------------------------------------
// recover_edge_consistency
// ---------------------------------------------------------------------------

#[test]
fn recover_edge_consistency_returns_current_tolerance() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let eh = brep.edges.keys().next().unwrap();
    let expected = brep.edge_tolerance(eh);
    let result = brep.recover_edge_consistency(eh).unwrap();
    assert!((result - expected).abs() < 1e-15);
}

#[test]
fn recover_edge_consistency_invalid_handle() {
    let mut brep = BRep::new(Tolerance::default());
    let bogus = EdgeHandle::default();
    let result = brep.recover_edge_consistency(bogus);
    assert!(result.is_err());
}

#[test]
fn recover_edge_consistency_remeasures_a_stale_stamp() {
    // Was a stub returning its input; it re-measures as if rebuilt: an
    // exact cube edge stamped 1e-3 returns to its default.
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let eh = brep.edges.keys().next().unwrap();
    brep.set_entity_tolerance(EntityHandle::Edge(eh), 1e-3);
    let result = brep.recover_edge_consistency(eh).unwrap();
    assert_eq!(result, Tolerance::default().linear());
    assert_eq!(brep.edges[eh].tolerance, None);
}

// ---------------------------------------------------------------------------
// recover_vertex_precision
// ---------------------------------------------------------------------------

#[test]
fn recover_vertex_precision_returns_current_tolerance() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let vh = brep.vertices.keys().next().unwrap();
    let expected = brep.vertex_tolerance(vh);
    let result = brep.recover_vertex_precision(vh).unwrap();
    assert!((result - expected).abs() < 1e-15);
}

#[test]
fn recover_vertex_precision_invalid_handle() {
    let mut brep = BRep::new(Tolerance::default());
    let bogus = VertexHandle::default();
    let result = brep.recover_vertex_precision(bogus);
    assert!(result.is_err());
}

#[test]
fn recover_vertex_precision_remeasures_a_stale_stamp() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let vh = brep.vertices.keys().next().unwrap();
    brep.set_entity_tolerance(EntityHandle::Vertex(vh), 1e-3);
    let result = brep.recover_vertex_precision(vh).unwrap();
    assert_eq!(result, Tolerance::default().linear());
    assert_eq!(brep.vertices[vh].tolerance, None);
}
