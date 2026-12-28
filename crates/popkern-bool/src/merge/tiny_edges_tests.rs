//! What the tiny-edge step takes out, and what it leaves however short.

use popkern_core::decision::record;
use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::geometry::{NurbsCurve, Point3};
use popkern_core::topology::{EdgeHandle, FaceHandle};

use super::{TinyEdge, TinyEdgeReason, collapse_tiny_edges};
use crate::decision::BoolDecision;
use crate::merge::graph::{EdgeSource, FaceRef, IntersectionGraph, NodeSource, Operand};

const REACH: f64 = 1e-8;

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn cubic(points: [Point3; 4]) -> CurveOnEdge {
    CurveOnEdge {
        geometry: CurveGeometry::Nurbs(NurbsCurve {
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control_points: points.to_vec(),
            weights: vec![1.0; 4],
        }),
        t_start: 0.0,
        t_end: 1.0,
    }
}

/// A curve from the origin and back, `size` long: along itself, or round.
fn there_and_back(size: f64, width: f64) -> CurveOnEdge {
    cubic([p(0.0, 0.0), p(size, width), p(size, -width), p(0.0, 0.0)])
}

fn shared() -> EdgeSource {
    EdgeSource::Shared {
        face_a: FaceHandle::default(),
        face_b: FaceHandle::default(),
        operands: [Operand::A, Operand::B],
    }
}

fn own() -> EdgeSource {
    EdgeSource::Original(Operand::A, EdgeHandle::default())
}

/// The step over one edge with `curve` from a node at the origin to one at
/// `to`: what it took out, and how many sides are left on faces and nodes.
fn step(
    source: EdgeSource,
    curve: CurveOnEdge,
    to: Point3,
    reaches: &[(Point3, f64)],
) -> (Vec<TinyEdge>, usize) {
    let mut graph = IntersectionGraph::new();
    let from = graph.add_node(p(0.0, 0.0), NodeSource::Intersection);
    let end = if to == p(0.0, 0.0) {
        from
    } else {
        graph.add_node(to, NodeSource::Intersection)
    };
    let (fwd, twin) = graph.add_half_edge_pair(from, end, source, Some(curve));
    for (h, operand) in [(fwd, Operand::A), (twin, Operand::B)] {
        let face = FaceHandle::default();
        graph.set_half_edge_face(h, FaceRef { operand, face });
    }
    let (_, log) = record(|| collapse_tiny_edges(&mut graph, reaches, REACH));
    let on_faces: usize = graph.face_edges.values().map(Vec::len).sum();
    let on_nodes: usize = graph.nodes.iter().map(|n| n.outgoing.len()).sum();
    assert_eq!(on_faces, on_nodes, "an edge is out of both or neither");
    let taken = log.details::<BoolDecision>().filter_map(|d| match d {
        BoolDecision::TinyEdgeCollapsed(edge) => Some(*edge),
        _ => None,
    });
    (taken.collect(), on_faces)
}

fn reasons(source: EdgeSource, curve: CurveOnEdge) -> Vec<TinyEdgeReason> {
    let (taken, left) = step(source, curve, p(0.0, 0.0), &[]);
    assert_eq!(left, 2 - 2 * taken.len());
    taken.iter().map(|t| t.reason).collect()
}

#[test]
fn an_edge_within_its_vertex_goes_whoever_made_it() {
    let tiny = || there_and_back(5e-9, 2e-9);
    assert_eq!(
        reasons(shared(), tiny()),
        [TinyEdgeReason::CurveWithinVertex]
    );
    assert_eq!(reasons(own(), tiny()), [TinyEdgeReason::EdgeWithinVertex]);
}

#[test]
fn a_curve_out_and_back_goes_and_a_loop_stays_whatever_their_size() {
    for size in [1e-4, 1e-2, 1.0] {
        let spur = reasons(shared(), there_and_back(size, 0.0));
        assert_eq!(spur, [TinyEdgeReason::CurveOutAndBack]);
        assert!(reasons(shared(), there_and_back(size, 0.3 * size)).is_empty());
        // An operand's own edge bounds its faces.
        assert!(reasons(own(), there_and_back(size, 0.0)).is_empty());
    }
}

#[test]
fn an_edge_between_two_vertices_stays_however_short() {
    let to = p(3e-9, 0.0);
    let third = p(1e-9, 0.0);
    let (taken, left) = step(
        shared(),
        cubic([p(0.0, 0.0), third, p(2e-9, 0.0), to]),
        to,
        &[],
    );
    assert!(taken.is_empty());
    assert_eq!(left, 2);
}

#[test]
fn a_vertex_takes_what_lies_within_its_own_reach() {
    let loop_ = || there_and_back(5e-8, 5e-8);
    let grown = [(p(0.0, 0.0), 1e-7)];
    let elsewhere = [(p(1.0, 0.0), 1e-7)];
    for (reaches, taken) in [(&grown, 1), (&elsewhere, 0)] {
        let (edges, _) = step(shared(), loop_(), p(0.0, 0.0), reaches);
        assert_eq!(edges.len(), taken);
    }
}
