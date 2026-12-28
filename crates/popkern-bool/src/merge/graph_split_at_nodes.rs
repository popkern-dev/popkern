//! Whether a node lies on a shared (intersection-curve) graph edge, with a
//! conservative bounds prefilter (PK-708).

use popkern_core::geometry::Point3;

use super::graph::{EdgeSource, IntersectionGraph};
use super::graph_split::point_on_segment;

/// A box that certainly contains half-edge `i` (shared or not): the edge's
/// chord for an edge without a curve, the span's ends for a line, the
/// whole circle or ellipse for conics, the control hull for a NURBS
/// curve; `None` (test everything) for curves without a cheap bound.
pub(crate) fn shared_edge_bounds(graph: &IntersectionGraph, i: usize) -> Option<(Point3, Point3)> {
    use popkern_core::geometry::curve::{CurveEval, CurveGeometry};
    let he = &graph.half_edges[i];
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut take = |p: Point3| {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    };
    let sphere = |c: Point3, r: f64| {
        (
            Point3::new(c.x - r, c.y - r, c.z - r),
            Point3::new(c.x + r, c.y + r, c.z + r),
        )
    };
    match &he.curve {
        None => {
            take(graph.nodes[he.origin].position);
            take(graph.nodes[graph.half_edges[he.twin].origin].position);
        }
        Some(curve) => match &curve.geometry {
            CurveGeometry::Line { .. } => {
                take(curve.geometry.point_at(curve.t_start));
                take(curve.geometry.point_at(curve.t_end));
            }
            CurveGeometry::Circle { center, radius, .. }
            | CurveGeometry::Arc { center, radius, .. } => return Some(sphere(*center, *radius)),
            CurveGeometry::Ellipse {
                center,
                u_basis,
                v_basis,
                ..
            } => return Some(sphere(*center, u_basis.length() + v_basis.length())),
            CurveGeometry::Nurbs(n) => n.control_points.iter().copied().for_each(&mut take),
            CurveGeometry::Parabola { .. } | CurveGeometry::Hyperbola { .. } => return None,
        },
    }
    lo.x.is_finite().then_some((lo, hi))
}

/// Whether `p` lies in `bound` grown by `tolerance`; no bound holds
/// everything.
pub(crate) fn within_bounds(bound: Option<(Point3, Point3)>, p: &Point3, tolerance: f64) -> bool {
    bound.is_none_or(|(lo, hi)| {
        p.x >= lo.x - tolerance
            && p.y >= lo.y - tolerance
            && p.z >= lo.z - tolerance
            && p.x <= hi.x + tolerance
            && p.y <= hi.y + tolerance
            && p.z <= hi.z + tolerance
    })
}

/// Whether node `node` lies on the interior of shared half-edge `i`'s
/// curve within `tolerance` (positionally clear of both its ends).
pub(crate) fn node_splits_edge(
    graph: &IntersectionGraph,
    i: usize,
    node: usize,
    tolerance: f64,
) -> bool {
    let pos = graph.nodes[node].position;
    let he = &graph.half_edges[i];
    let twin_origin = graph.half_edges[he.twin].origin;
    // Distance from the node to the edge's CURVE (shared
    // edges carry true intersection geometry — circles
    // included; the chord test would miss them).
    if let Some(curve) = &he.curve {
        let eval: &dyn popkern_core::geometry::curve::CurveEval = &curve.geometry;
        let (t0, t1) = (curve.t_start, curve.t_end);
        let mut best = f64::INFINITY;
        let mut best_t = t0;
        for k in 0..=64 {
            let t = t0 + (t1 - t0) * k as f64 / 64.0;
            let d = eval.point_at(t).distance_to(&pos);
            if d < best {
                best = d;
                best_t = t;
            }
        }
        let (mut lo, mut hi) = (
            (best_t - (t1 - t0) / 64.0).max(t0.min(t1)),
            (best_t + (t1 - t0) / 64.0).min(t0.max(t1)),
        );
        for _ in 0..40 {
            let m1 = lo + (hi - lo) / 3.0;
            let m2 = hi - (hi - lo) / 3.0;
            if eval.point_at(m1).distance_to(&pos) < eval.point_at(m2).distance_to(&pos) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        let t = 0.5 * (lo + hi);
        // Interior only — endpoint touches are already
        // nodes. POSITIONAL, not parametric: a record's
        // genuine crossing can sit arbitrarily close to
        // its end in parameter while being a distinct 3D
        // junction (measured, PK-491: the m5 tip-cone
        // groove wall crosses the cone seam 1.2e-3 rad
        // before its endpoint — relative parameter
        // 8.5e-4 — and the old 1e-3 parametric exclusion
        // vetoed the split; the seam-hit junction never
        // formed, the unsplit seam edge self-overlapped
        // the chart polygon, and the tessellator's
        // grid fallback tore the served tip band).
        let p_split = eval.point_at(t);
        let start_pos = graph.nodes[he.origin].position;
        let end_pos = graph.nodes[twin_origin].position;
        let interior = p_split.distance_to(&start_pos) > tolerance
            && p_split.distance_to(&end_pos) > tolerance;
        interior && p_split.distance_to(&pos) < tolerance
    } else {
        let p0 = graph.nodes[he.origin].position;
        let p1 = graph.nodes[twin_origin].position;
        point_on_segment(&pos, &p0, &p1, tolerance).is_some()
    }
}

/// How many times a node lies on a shared edge that runs on past it
/// unsplit: none where the vertex table found every one.
pub(crate) fn unsplit_junctions(graph: &IntersectionGraph, tolerance: f64) -> usize {
    let mut count = 0;
    for i in (0..graph.half_edges.len()).filter(|&i| {
        let he = &graph.half_edges[i];
        i < he.twin && matches!(he.source, EdgeSource::Shared { .. })
    }) {
        let bound = shared_edge_bounds(graph, i);
        let ends = [
            graph.half_edges[i].origin,
            graph.half_edges[graph.half_edges[i].twin].origin,
        ];
        count += (0..graph.nodes.len())
            .filter(|&n| {
                let p = graph.nodes[n].position;
                !ends.contains(&n)
                    && within_bounds(bound, &p, tolerance)
                    && node_splits_edge(graph, i, n, tolerance)
            })
            .count();
    }
    count
}
