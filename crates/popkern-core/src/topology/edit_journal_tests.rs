//! The edit journal (PK-1394).

use super::*;
use crate::geometry::Vec3;
use crate::mechanism::{Mechanism, with_disabled};
use crate::tolerance::Tolerance;

fn cube() -> BRep {
    BRep::unit_cube(Tolerance::default()).expect("cube")
}

fn any_vertex(b: &BRep) -> VertexHandle {
    b.vertices.keys().next().expect("a vertex")
}

fn any_edge(b: &BRep) -> EdgeHandle {
    b.edges.keys().next().expect("an edge")
}

#[test]
fn a_mark_with_no_write_reads_no_changes() {
    let mut b = cube();
    let mark = b.journal_mark();
    assert!(b.changes_since(&mark).is_empty());
}

#[test]
fn a_moved_vertex_changes_its_edges() {
    let mut b = cube();
    let v = any_vertex(&b);
    let mark = b.journal_mark();
    let p = b.vertices[v].position + Vec3::new(0.0, 0.0, 1e-7);
    b.set_vertex_position(v, p);
    let c = b.changes_since(&mark);
    assert_eq!(c.moved_vertices, [v].into());
    let edges = c.edges(&b);
    assert_eq!(edges.len(), 3, "a cube corner has three edges: {edges:?}");
    for e in edges {
        let ends = b.edge_fins(e).into_iter().map(|h| b.half_edges[h].origin);
        assert!(ends.into_iter().any(|o| o == v));
    }
}

#[test]
fn curve_and_pcurve_writes_are_read_after_the_mark_only() {
    let mut b = cube();
    let e = any_edge(&b);
    let fin = b.edges[e].half_edge;
    // A write before the mark is not a change after it.
    let curve = b.edges[e].curve.clone();
    b.set_edge_curve(e, curve.clone());
    let mark = b.journal_mark();
    assert!(b.changes_since(&mark).is_empty());
    b.set_edge_curve(e, curve);
    let pc = b.half_edges[fin].pcurve.clone();
    b.edit_fin_pcurve(fin, |p| *p = pc);
    let c = b.changes_since(&mark);
    assert_eq!(c.curves, [e].into());
    assert_eq!(c.fins, [fin].into());
    assert_eq!(c.edges(&b), [e].into());
}

#[test]
fn an_entity_created_after_the_mark_is_new_unless_carried() {
    let mut b = cube();
    let mark = b.journal_mark();
    let e = any_edge(&b);
    let copy = b.edges[e].clone();
    let added = b.edges.insert(copy.clone());
    let carried = b.edges.insert(copy);
    b.journal_carry_edge(carried);
    let c = b.changes_since(&mark);
    assert!(c.new_edges.contains(&added));
    assert!(!c.new_edges.contains(&carried));
    // A carried entity written later is still a change.
    b.set_edge_curve(carried, None);
    assert!(b.changes_since(&mark).curves.contains(&carried));
}

#[test]
fn a_reissued_slot_is_new() {
    let mut b = cube();
    let e = any_edge(&b);
    let copy = b.edges[e].clone();
    let spare = b.edges.insert(copy.clone());
    b.edges.remove(spare);
    let mark = b.journal_mark();
    let reissued = b.edges.insert(copy);
    assert_ne!(reissued, spare);
    assert!(b.changes_since(&mark).new_edges.contains(&reissued));
}

#[test]
fn a_clone_carries_the_journal() {
    let mut b = cube();
    let v = any_vertex(&b);
    let mark = b.journal_mark();
    let mut c = b.clone();
    let p = c.vertices[v].position + Vec3::new(1e-7, 0.0, 0.0);
    c.set_vertex_position(v, p);
    assert_eq!(c.changes_since(&mark).moved_vertices, [v].into());
    assert!(b.changes_since(&mark).is_empty());
}

#[test]
fn a_face_use_pcurve_stamps_its_fin() {
    let mut b = cube();
    let e = any_edge(&b);
    let fin = b.edges[e].half_edge;
    let face = b.loops[b.half_edges[fin].loop_].face;
    let pc = b.half_edges[fin]
        .pcurve
        .clone()
        .expect("a cube fin has a pcurve");
    let mark = b.journal_mark();
    assert!(b.set_face_use_pcurve(face, fin, pc));
    assert_eq!(b.changes_since(&mark).fins, [fin].into());
    let mark = b.journal_mark();
    b.remove_face_use_pcurves_on(face);
    assert_eq!(b.changes_since(&mark).fins, [fin].into());
}

#[test]
#[should_panic(expected = "changed without a stamp")]
fn a_write_bypassing_the_journal_is_caught_by_the_shadow_check() {
    let mut b = cube();
    let v = any_vertex(&b);
    let mark = b.journal_mark();
    b.vertices[v].position.z += 1e-7;
    let _ = b.changes_since(&mark);
}

#[test]
fn the_bypassing_write_passes_unseen_with_the_shadow_check_off() {
    with_disabled(&[Mechanism::EditJournalShadow], || {
        let mut b = cube();
        let v = any_vertex(&b);
        let mark = b.journal_mark();
        b.vertices[v].position.z += 1e-7;
        assert!(b.changes_since(&mark).is_empty());
    });
}
