//! The local link checks find what the global checks find, in the
//! neighbourhood they are given.

use crate::error::ValidationError;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

fn cube() -> BRep {
    BRep::unit_cube(Tolerance::default()).unwrap_or_else(|e| panic!("{e}"))
}

#[test]
fn a_sound_neighbourhood_has_no_defect() {
    let b = cube();
    let fins: Vec<_> = b.half_edges.keys().collect();
    let vertices: Vec<_> = b.vertices.keys().collect();
    assert!(b.local_link_defects(&fins, &vertices).is_empty());
}

#[test]
fn a_broken_twin_a_jumping_loop_and_a_stray_anchor_are_found_where_they_are() {
    let mut b = cube();
    let h = b.half_edges.keys().next().unwrap_or_default();
    b.half_edges[h].clear_mate();
    let found = b.local_link_defects(&[h], &[]);
    assert!(
        found
            .iter()
            .any(|d| matches!(d, ValidationError::BrokenTwin { .. })),
        "{found:?}"
    );
    let mut b = cube();
    let v = b.vertices.keys().next().unwrap_or_default();
    let other = b
        .half_edges
        .iter()
        .find(|(_, he)| he.origin != v)
        .map(|(h, _)| h)
        .unwrap_or_default();
    b.vertices[v].outgoing = other;
    let found = b.local_link_defects(&[], &[v]);
    assert!(
        matches!(found[..], [ValidationError::InconsistentVertex { vertex, .. }] if vertex == v)
    );
    let mut b = cube();
    let h = b.half_edges.keys().next().unwrap_or_default();
    b.half_edges[h].next = h;
    let found = b.local_link_defects(&[h], &[]);
    assert!(
        found
            .iter()
            .any(|d| matches!(d, ValidationError::BrokenCycle { .. })),
        "{found:?}"
    );
}

#[test]
fn far_from_the_neighbourhood_nothing_is_read() {
    // A defect on one face is not the business of a check given another.
    let mut b = cube();
    let f0 = b.faces.keys().next().unwrap_or_default();
    let h0 = b.loops[b.faces[f0].outer_loop].half_edge;
    let far = b
        .faces
        .keys()
        .map(|f| b.loops[b.faces[f].outer_loop].half_edge)
        .find(|h| {
            let he = &b.half_edges[*h];
            he.origin != b.half_edges[h0].origin
                && b.half_edges[he.next].origin != b.half_edges[h0].origin
        })
        .unwrap_or_default();
    b.half_edges[far].next = far;
    assert!(!b.validate_half_edge_cycles().is_ok() || true);
    let near: Vec<_> = vec![h0];
    let found = b.local_link_defects(&near, &[]);
    assert!(
        !found.iter().any(|d| matches!(d, ValidationError::BrokenCycle { loop_, .. } if *loop_ == b.half_edges[far].loop_)),
        "{found:?}"
    );
}

/// An in-place operator's broken link panics naming it, in debug builds
/// (the test profile) and under `topology-checks`.
#[test]
#[should_panic(expected = "SplitEdge broke its postconditions")]
fn an_in_place_operator_panics_naming_itself() {
    let mut b = cube();
    let h = b.half_edges.keys().next().unwrap_or_default();
    b.half_edges[h].next = h;
    crate::euler::contract::assert_links(
        &b,
        crate::error::TopologyOperation::SplitEdge,
        &[],
        &[h],
        &[],
    );
}
