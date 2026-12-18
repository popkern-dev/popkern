//! Measured edge tolerance pins (PK-826).

use crate::tolerance::Tolerance;
use crate::topology::BRep;

#[test]
fn exact_bodies_keep_their_default_tolerances() {
    for mut b in [
        BRep::unit_cube(Tolerance::default()).unwrap(),
        BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap(),
        BRep::cone(1.0, 2.0, Tolerance::default()).unwrap(),
    ] {
        assert!(b.record_measured_edge_tolerances().is_empty());
        assert!(b.edges.values().all(|e| e.tolerance.is_none()));
    }
}

#[test]
fn a_misfit_pcurve_raises_its_edge_to_the_measured_gap() {
    let mut b = BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap();
    // Nudge one rim use's pcurve 20 resolutions in v (under the
    // model's 100-resolution max_imprecision): its image leaves the rim by exactly that much
    // along the cylinder's axis.
    let (he, edge) = b
        .half_edges
        .iter()
        .find(|(_, h)| h.origin == b.half_edges[h.mate().unwrap_or_default()].origin)
        .map(|(he, h)| (he, h.edge))
        .unwrap();
    let pc = b.half_edges[he].pcurve.clone().unwrap();
    b.half_edges[he].pcurve = Some(pc.translated_uv(0.0, 20.0 * Tolerance::default().linear()));
    let raised = b.record_measured_edge_tolerances();
    assert_eq!(raised, vec![edge]);
    let tol = b.edges[edge].tolerance.unwrap();
    let l = Tolerance::default().linear();
    assert!((20.0 * l..40.0 * l).contains(&tol), "recorded {tol}");
    assert!(b.validate_pcurve_consistency_all().is_empty());
}

#[test]
fn a_misfit_past_the_ceiling_is_rebuilt_not_stamped() {
    // A 300-resolution nudge, past the 100-resolution ceiling: once recorded as measured
    // (PK-885), now a stale pcurve the tolerance policy rebuilds from the
    // edge's curve (contract item 7, shrink by rebuilding), leaving the
    // edge at its default.
    let mut b = BRep::cylinder(1.0, 2.0, Tolerance::default()).unwrap();
    let (he, edge) = b
        .half_edges
        .iter()
        .find(|(_, h)| h.origin == b.half_edges[h.mate().unwrap_or_default()].origin)
        .map(|(he, h)| (he, h.edge))
        .unwrap();
    let pc = b.half_edges[he].pcurve.clone().unwrap();
    b.half_edges[he].pcurve = Some(pc.translated_uv(0.0, 300.0 * Tolerance::default().linear()));
    b.record_measured_edge_tolerances();
    assert_eq!(b.edges[edge].tolerance, None);
    assert!(b.fin_measure(he).unwrap().deviation < 1e-9);
    assert!(b.tolerance_census().holds_contract());
}
