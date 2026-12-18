//! The stamp census.

use crate::tolerance::Tolerance;
use crate::topology::BRep;

#[test]
fn an_exact_body_holds_the_contract() {
    let b = BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap();
    let c = b.tolerance_census_audited();
    assert!(c.holds_contract(), "{c:?}");
    assert_eq!(
        (c.vertices.explicit, c.edges.explicit, c.faces.explicit),
        (0, 0, 0)
    );
    assert_eq!(c.audit_excesses, 0, "{c:?}");
}

#[test]
fn an_edge_stamped_under_its_deviation_is_counted() {
    let mut b = BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap();
    let he = b
        .half_edges
        .iter()
        .find(|(_, h)| h.origin == b.half_edges[h.mate().unwrap_or_default()].origin)
        .map(|(he, _)| he)
        .unwrap();
    let pc = b.half_edges[he].pcurve.clone().unwrap();
    b.half_edges[he].pcurve = Some(pc.translated_uv(0.0, 20.0 * Tolerance::default().linear()));
    let c = b.tolerance_census();
    assert_eq!(c.under_stamped_edges, 1, "{c:?}");
    assert!((19.0..21.0).contains(&c.worst_under_stamp), "{c:?}");
}

#[test]
fn a_vertex_inside_its_edges_tube_breaks_the_ordering() {
    // Under the old ordering (vertex <= edge) a body may stamp an edge
    // past its vertices; the contract reads it as the tube leaving the
    // ball.
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let e = b.edges.keys().next().unwrap();
    b.edges[e].tolerance = Some(1.0e-5);
    let c = b.tolerance_census();
    assert_eq!(c.ends_past_ball, 0);
    assert_eq!(c.tubes_past_ball, 4, "both fins, both ends: {c:?}");
    assert_eq!(c.under_stamped_edges, 0);
}

#[test]
fn an_end_past_its_ball_is_a_closure_violation() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let v = b.vertices.keys().next().unwrap();
    b.vertices[v].position.z += 5.0e-6;
    let c = b.tolerance_census();
    assert!(c.ends_past_ball >= 3, "{c:?}");
}
