use super::*;
use crate::merge::graph::Operand;

/// One straight operand edge of A from the origin to (1, 0, 0).
fn one_edge() -> (IntersectionGraph, EdgeHandle) {
    let mut g = IntersectionGraph::new();
    let n0 = g.add_node(Point3::new(0.0, 0.0, 0.0), NodeSource::Intersection);
    let n1 = g.add_node(Point3::new(1.0, 0.0, 0.0), NodeSource::Intersection);
    let edge = EdgeHandle::default();
    g.add_half_edge_pair(n0, n1, EdgeSource::Original(Operand::A, edge), None);
    (g, edge)
}

/// The nodes the half-edges leaving `node` end at.
fn neighbours(g: &IntersectionGraph, node: usize) -> usize {
    g.half_edges.iter().filter(|he| he.origin == node).count()
}

/// A hit whose group anchors at another member within the snap of its
/// edge splits the edge at the anchor, the vertex the group's record
/// ends take: one node for the vertex. Split at its own place (the
/// graph's identity), the edge took a node beside the anchor and the
/// record ended off it (generated corpus YC-V 963, and a hit one
/// rounding off its anchor in a turned step).
#[test]
fn a_hit_splits_its_edge_at_its_anchor_within_the_snap() {
    let (mut g, edge) = one_edge();
    let own = Point3::new(0.5, 0.0, 0.0);
    let anchor = Point3::new(0.5, 3e-7, 0.0);
    let splits = split_operand_edges_at_hits(&mut g, &[(0, edge, anchor, own)], 1e-6, None);
    assert_eq!(splits, 1);
    let node = g.find_node_exact(&anchor).expect("the vertex's node");
    assert_eq!(neighbours(&g, node), 2, "both pieces meet the vertex");
    assert!(
        g.find_node_exact(&own).is_none(),
        "no node at the hit's place"
    );
}

/// A group spread past the snap (a step of 1.5 tolerances bridged by a
/// record end's ball) leaves the edge at the hit's own place: moving the
/// edge onto the anchor would carry it off its faces.
#[test]
fn a_hit_whose_anchor_lies_past_the_snap_splits_at_its_own_place() {
    let (mut g, edge) = one_edge();
    let own = Point3::new(0.5, 0.0, 0.0);
    let anchor = Point3::new(0.5, 1.5e-6, 0.0);
    let splits = split_operand_edges_at_hits(&mut g, &[(0, edge, anchor, own)], 1e-6, None);
    assert_eq!(splits, 1);
    assert!(g.find_node_exact(&own).is_some());
    assert!(g.find_node_exact(&anchor).is_none());
}

/// A hit on an existing node splits nothing, as under the graph's own
/// identity (a ball's pole resting on a box face).
#[test]
fn a_hit_on_a_node_leaves_the_edge_whole() {
    let (mut g, edge) = one_edge();
    let own = Point3::new(0.5, 0.0, 0.0);
    g.add_node(own, NodeSource::Intersection);
    let splits = split_operand_edges_at_hits(&mut g, &[(0, edge, own, own)], 1e-6, None);
    assert_eq!(splits, 0);
    assert_eq!(g.half_edges.len(), 2);
}

/// An edge already ending at the anchor's node takes no second split.
#[test]
fn an_edge_ending_at_the_anchor_takes_no_second_split() {
    let (mut g, edge) = one_edge();
    let anchor = Point3::new(0.5, 3e-7, 0.0);
    let first = split_operand_edge_at(&mut g, (0, edge), anchor, 1e-6, None);
    assert_eq!(first, EdgeAtVertex::Split);
    let again = split_operand_edge_at(&mut g, (0, edge), anchor, 1e-6, None);
    assert_eq!(again, EdgeAtVertex::Already);
    assert_eq!(g.half_edges.len(), 4);
}
