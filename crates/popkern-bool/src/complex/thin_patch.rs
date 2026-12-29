//! Pieces of two bodies' faces that lie on each other though their faces do
//! not.
//!
//! Beside a place two surfaces touch in they stand within the resolution of
//! each other over a zone far wider than it. A piece cut out there, one on
//! each body, bounded by the same edges, with nothing between the two, is one
//! patch, as a patch of two coincident faces is: read as two, the solids'
//! sides there were told by rounding and the sides of the result did not match
//! (corpus CC-V 10100091: a triangle 4 microns long at the touch, between an
//! arm of the crossing and the two rims, the cones 5e-9 apart across it).

use std::collections::BTreeMap;

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceOnFace};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::BRep;

use super::spans::SpanRep;
use crate::merge::graph::{FaceRef, IntersectionGraph};
use crate::merge::walk::Fragment;

/// Places an edge is read at, and shares of the way between two of them.
const ALONG: usize = 4;
const ACROSS: [f64; 3] = [0.25, 0.5, 0.75];

/// Whether pieces `x` and `y`, of different bodies and bounded by the same
/// edges, are one patch: on one side of those edges, and their surfaces
/// nowhere between them more than `reach` apart.
pub(super) fn is_one_patch(
    graph: &IntersectionGraph,
    (x, y): (&Fragment, &Fragment),
    reps: &BTreeMap<usize, SpanRep>,
    operands: &[&BRep],
    reach: f64,
) -> bool {
    let surface = |f: FaceRef| {
        let face = operands.get(f.operand.index())?.faces.get(f.face)?;
        face.surface.as_ref()
    };
    let (Some(on), Some(other)) = (surface(x.face), surface(y.face)) else {
        return false;
    };
    let rim = rim_points(graph, x);
    let foot = |s: &SurfaceOnFace, p: &Point3| {
        let (u, v) = s.geometry.closest_point(p)?;
        Some(s.geometry.point_at(u, v))
    };
    let near = |from: &SurfaceOnFace, to: &SurfaceOnFace, p: &Point3| {
        let q = foot(from, p)?;
        Some(foot(to, &q)?.distance_to(&q) <= reach)
    };
    // From both: off a great circle's plane every foot on the ball is on the
    // circle again, and only the plane's own points show the two apart.
    let within = |p: &Point3| near(on, other, p) == Some(true) && near(other, on, p) == Some(true);
    let between = rim.iter().enumerate().flat_map(|(i, p)| {
        let on = rim[i + 1..].iter();
        on.flat_map(|q| ACROSS.map(|s| *p + (*q - *p) * s))
    });
    on_one_side(graph, (x, on), (y, other), reps) == Some(true)
        && between.into_iter().all(|p| within(&p))
}

/// Places along the piece's edges.
fn rim_points(graph: &IntersectionGraph, piece: &Fragment) -> Vec<Point3> {
    let edges = piece.outer_loop.iter();
    edges
        .flat_map(|&h| {
            let he = &graph.half_edges[h];
            let twin = &graph.half_edges[he.twin];
            let (from, to) = (
                graph.nodes[he.origin].position,
                graph.nodes[twin.origin].position,
            );
            let curve = he.curve.as_ref().or(twin.curve.as_ref());
            (0..ALONG).map(move |k| {
                let s = k as f64 / ALONG as f64;
                curve.map_or(from + (to - from) * s, |c| {
                    c.geometry.point_at(c.t_start + (c.t_end - c.t_start) * s)
                })
            })
        })
        .collect()
}

/// Whether the two lie on one side of an edge both have. A face lies left of
/// its loops, seen against its chart's normal, where its flag is set; `None`
/// where they share no edge or a normal is not to be had.
fn on_one_side(
    graph: &IntersectionGraph,
    (x, on): (&Fragment, &SurfaceOnFace),
    (y, other): (&Fragment, &SurfaceOnFace),
    reps: &BTreeMap<usize, SpanRep>,
) -> Option<bool> {
    let run = |h: usize| {
        let key = h.min(graph.half_edges[h].twin);
        let rep = reps.get(&key)?;
        Some((rep.key, (h == key) == rep.same_dir))
    };
    let (h, key, way) = x
        .outer_loop
        .iter()
        .find_map(|&h| run(h).map(|(key, way)| (h, key, way)))?;
    let runs = y.outer_loop.iter().filter_map(|&h| run(h));
    let mate = runs.into_iter().find(|&(k, _)| k == key)?.1;
    let he = &graph.half_edges[h];
    let curve = he.curve.as_ref();
    let curve = curve.or(graph.half_edges[he.twin].curve.as_ref());
    let at = |s: f64| {
        curve.map_or(graph.nodes[he.origin].position, |c| {
            c.geometry.point_at(c.t_start + (c.t_end - c.t_start) * s)
        })
    };
    let normal = |s: &SurfaceOnFace, way: bool, p: &Point3| -> Option<Vec3> {
        let (u, v) = s.geometry.closest_point(p)?;
        let n = s.geometry.normal_at(u, v).normalized()?;
        Some(if s.orientation == way { n } else { -n })
    };
    // The middle of the edge may be a pole, where a chart has no normal.
    [0.5, 0.25, 0.75].into_iter().find_map(|s| {
        let p = at(s);
        Some(normal(on, way, &p)?.dot(&normal(other, mate, &p)?) > 0.0)
    })
}

#[cfg(test)]
#[path = "thin_patch_tests.rs"]
mod tests;
