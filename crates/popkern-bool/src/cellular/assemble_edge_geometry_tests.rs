//! An edge follows the curve the graph has for it, or is refused.

use super::*;
use crate::merge::graph::{NodeSource, Operand};
use popkern_core::geometry::Vec3;
use popkern_core::geometry::curve::CurveEval;

/// One edge between two ends of a half circle of radius 0.1 about the
/// origin, the graph's curve for it being `stored`.
fn drawn(stored: Option<CurveOnEdge>) -> Result<CurveGeometry, BoolError> {
    let half = circle(Point3::new(0.0, 0.0, 0.0));
    let (from, to) = (
        half.geometry.point_at(half.t_start),
        half.geometry.point_at(half.t_end),
    );
    let mut graph = IntersectionGraph::new();
    let a = graph.add_node(from, NodeSource::Intersection);
    let b = graph.add_node(to, NodeSource::Intersection);
    let source = EdgeSource::Split {
        operand: Operand::A,
        original: EdgeHandle::default(),
    };
    graph.add_half_edge_pair(a, b, source, stored);
    let mut builder = BRepBuilder::new();
    let (v, w) = (builder.add_vertex(from), builder.add_vertex(to));
    let (edge, ..) = builder.add_edge(v, w);
    attach_edge_curve(&mut builder, &graph, 0, edge, a, b)?;
    let curve = builder.brep().edges[edge].curve.clone();
    Ok(curve.expect("a curve").geometry)
}

fn circle(centre: Point3) -> CurveOnEdge {
    CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center: centre,
            normal: Vec3::new(0.0, 0.0, 1.0),
            radius: 0.1,
        },
        t_start: 0.0,
        t_end: std::f64::consts::PI,
    }
}

#[test]
fn an_edge_takes_its_curve_or_is_straight_where_it_has_none() {
    let on = drawn(Some(circle(Point3::new(0.0, 0.0, 0.0)))).expect("on its curve");
    assert!(matches!(on, CurveGeometry::Circle { .. }), "{on:?}");
    let bare = drawn(None).expect("straight");
    assert!(bare.is_line(), "{bare:?}");
}

/// The curve passes 0.05 from the edge's ends: a straight edge was served
/// in its place.
#[test]
fn an_edge_its_curve_does_not_reach_is_refused() {
    let error = drawn(Some(circle(Point3::new(0.0, 0.0, 0.05)))).expect_err("no edge");
    assert!(
        matches!(
            error,
            BoolError::MergeFailed(MergeFault::EdgeOffItsCurve { off, .. }) if off > 0.05
        ),
        "{error}"
    );
}

/// A curve that stops within the ball its end's vertex carries is the
/// edge's, and so is one within the edge's own tube; past both, it is refused. Recorded failing state:
/// one limit for every vertex refused a loose pin's channel edge, 1.8e-6
/// from a vertex whose ball said so, and an imported weldment's edge cut
/// 1.4e-6 off its curve, which its file gives no closer.
#[test]
fn an_edge_s_curve_may_stop_within_its_vertices_balls_and_its_tube() {
    let off = 3e-6;
    let half = circle(Point3::new(0.0, 0.0, off));
    let at = |t: f64| circle(Point3::new(0.0, 0.0, 0.0)).geometry.point_at(t);
    let taken = |ball: Option<f64>, tube: Option<f64>| {
        let mut graph = IntersectionGraph::new();
        let ends = [at(half.t_start), at(half.t_end)];
        let [a, b] = ends.map(|p| graph.add_node(p, NodeSource::Intersection));
        for node in [a, b] {
            graph.vertex_balls.extend(ball.map(|x| (node, x)));
        }
        let source = EdgeSource::Original(Operand::A, EdgeHandle::default());
        let edge = (Operand::A, EdgeHandle::default());
        graph.edge_tolerances.extend(tube.map(|t| (edge, t)));
        graph.add_half_edge_pair(a, b, source, Some(half.clone()));
        let mut builder = BRepBuilder::new();
        let [v, w] = ends.map(|p| builder.add_vertex(p));
        let (edge, ..) = builder.add_edge(v, w);
        attach_edge_curve(&mut builder, &graph, 0, edge, a, b).is_ok()
    };
    assert!(taken(Some(off), None));
    assert!(!taken(Some(0.5 * off), None));
    assert!(!taken(None, None));
    assert!(taken(None, Some(off)));
    assert!(!taken(None, Some(0.5 * off)));
}
