//! Tolerant entities are listed with what they need, and a stamp whose
//! cause was healed is taken back.

use super::*;

/// A rod whose rim edge strays from its faces by `off` along the axis,
/// settled: the rim's stamp and its vertex's hold the misfit.
fn sloppy_rod(off: f64) -> (BRep, EdgeHandle) {
    let mut b = BRep::cylinder(1.0, 2.0).unwrap();
    let rim = b
        .edges
        .keys()
        .find(|&e| b.edge_vertices(e).is_some_and(|(start, end)| start == end))
        .unwrap();
    shift(&mut b, rim, off);
    b.measure_and_settle();
    (b, rim)
}

fn shift(b: &mut BRep, rim: EdgeHandle, off: f64) {
    let mut curve = b.edges[rim].curve.clone().unwrap();
    crate::topology::brep::transform_curve_on_edge(
        &mut curve,
        &crate::geometry::Transform3::translation(0.0, 0.0, off),
        1.0,
    );
    b.set_edge_curve(rim, Some(curve));
}

#[test]
fn an_exact_body_has_no_tolerant_entity() {
    let mut b = BRep::cylinder(1.0, 2.0).unwrap();
    assert!(b.tolerant_entities().is_empty());
    assert!(b.retract_tolerances().is_empty());
}

#[test]
fn a_healed_edge_loses_its_stamp_and_a_gapped_one_keeps_it() {
    let off = 5e-7;
    let (gapped, rim) = sloppy_rod(off);
    let found = gapped.tolerant_entities();
    let edge = found
        .iter()
        .find(|t| t.entity == EntityHandle::Edge(rim))
        .unwrap();
    assert!(edge.stamp >= off, "{edge:?}");
    assert_eq!(edge.needed, Some(edge.stamp), "still needed: {edge:?}");
    assert!(
        found
            .iter()
            .any(|t| matches!(t.entity, EntityHandle::Vertex(_)))
    );

    // Control: nothing healed, nothing taken back.
    let mut kept = gapped.clone();
    assert!(kept.retract_tolerances().is_empty());
    assert_eq!(kept.edges[rim].tolerance, gapped.edges[rim].tolerance);

    let mut healed = gapped.clone();
    shift(&mut healed, rim, -off);
    let listed = healed.tolerant_entities();
    assert_eq!(listed.len(), found.len(), "the stamps outlive the cause");
    assert!(listed.iter().all(|t| t.needed.is_none()), "{listed:?}");
    assert_eq!(healed.retract_tolerances(), listed);
    assert!(healed.tolerant_entities().is_empty());
    assert!(healed.validate().is_ok());
}

#[test]
fn a_stamp_wider_than_its_need_is_lowered_to_it() {
    let (mut b, rim) = sloppy_rod(5e-7);
    let need = b.edges[rim].tolerance.unwrap();
    b.edges[rim].tolerance = Some(8.0 * need);
    b.settle_vertices_under_their_edges();
    let changed = b.retract_tolerances();
    assert!(!changed.is_empty());
    assert_eq!(b.edges[rim].tolerance, Some(need));
    assert!(b.tolerance_census().holds_contract());
    assert!(b.retract_tolerances().is_empty(), "a second call");
}

#[test]
fn an_edge_without_a_curve_keeps_its_stamp() {
    let (mut b, rim) = sloppy_rod(5e-7);
    b.set_edge_curve(rim, None);
    let stamp = b.edges[rim].tolerance;
    b.retract_tolerances();
    assert_eq!(b.edges[rim].tolerance, stamp);
}
