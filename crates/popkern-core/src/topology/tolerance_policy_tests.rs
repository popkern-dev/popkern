//! The tolerance policy.

use crate::tolerance::Tolerance;
use crate::topology::BRep;

#[test]
fn a_coarser_body_keeps_its_effective_tolerances() {
    let mut b = BRep::unit_cube(Tolerance::default().with_linear(1e-3)).unwrap();
    let made = b.keep_effective_tolerances_at(1e-6);
    assert_eq!(made, 8 + 12);
    assert!(b.vertices.values().all(|v| v.tolerance == Some(1e-3)));
    assert!(b.edges.values().all(|e| e.tolerance == Some(1e-3)));
    assert!(b.faces.values().all(|f| f.tolerance.is_none()));
}

#[test]
fn a_body_at_or_finer_than_the_operation_is_untouched() {
    for linear in [1e-6, 1e-7] {
        let mut b = BRep::unit_cube(Tolerance::default().with_linear(linear)).unwrap();
        assert_eq!(b.keep_effective_tolerances_at(1e-6), 0);
        assert!(b.vertices.values().all(|v| v.tolerance.is_none()));
    }
}

#[test]
fn an_exact_body_settles_to_no_stamps() {
    let mut b = BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap();
    let r = b.measure_and_settle();
    assert_eq!((r.edges_stamped, r.vertices_stamped), (0, 0), "{r:?}");
    assert!(b.tolerance_census().holds_contract());
}

#[test]
fn a_misfit_edge_grows_and_its_vertices_cover_its_tube() {
    let mut b = BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap();
    let he = b
        .half_edges
        .iter()
        .find(|(_, h)| h.origin == b.half_edges[h.mate().unwrap_or_default()].origin)
        .map(|(he, _)| he)
        .unwrap();
    let pc = b.half_edges[he].pcurve.clone().unwrap();
    b.half_edges[he].pcurve = Some(pc.translated_uv(0.0, 2.0e-5));
    assert!(!b.tolerance_census().holds_contract());
    let edge = b.half_edges[he].edge;
    let mut touched = super::Touched::default();
    touched.edges.insert(edge);
    let r = b.settle_tolerances(&touched);
    assert_eq!(r.edges_stamped, 1, "{r:?}");
    assert!(r.vertices_stamped >= 1, "{r:?}");
    let t_e = b.edges[edge].tolerance.unwrap();
    assert!(
        (3.0e-5..3.1e-5).contains(&t_e),
        "margin 1.5 over 2e-5: {t_e}"
    );
    let c = b.tolerance_census();
    assert!(c.holds_contract(), "{c:?}");
}

#[test]
fn a_rebuilt_edge_returns_to_its_default() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let e = b.edges.keys().next().unwrap();
    b.edges[e].tolerance = Some(5e-5);
    let mut touched = super::Touched::default();
    touched.edges.insert(e);
    b.settle_tolerances(&touched);
    assert_eq!(
        b.edges[e].tolerance,
        Some(5e-5),
        "a touched stamp never shrinks"
    );
    let mut rebuilt = super::Touched::default();
    rebuilt.rebuilt.insert(e);
    b.settle_tolerances(&rebuilt);
    assert_eq!(b.edges[e].tolerance, None, "rebuilt exact: the default");
}

#[test]
fn untouched_entities_keep_their_stamps() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let mut keys = b.edges.keys();
    let (e1, e2) = (keys.next().unwrap(), keys.next().unwrap());
    b.edges[e2].tolerance = Some(3e-5);
    let mut touched = super::Touched::default();
    touched.edges.insert(e1);
    b.settle_tolerances(&touched);
    assert_eq!(b.edges[e2].tolerance, Some(3e-5));
}
