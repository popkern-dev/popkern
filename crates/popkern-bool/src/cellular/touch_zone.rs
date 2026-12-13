//! The zone a tangent crossing spreads its arms' directions over
//! (PK-1401).
//!
//! A traced point lies on both surfaces within the tolerance, so it may
//! stand `ε / sin θ` off their curve, `θ` the angle they cross at there.
//! Toward a point where they are tangent `θ` falls to nothing and the
//! arms wander: on a plane crossing a millimetre surface of revolution
//! two arms 40 degrees apart ran side by side for 17 tolerances out of
//! their node, and the walk, reading their bearings there, paired them
//! with the wrong neighbours (generated corpus PR-V 1492). An arm's
//! bearing is its curve's own from where its distance `d` from the node
//! outgrows that error, `d sin θ ≥ 4ε` (at most a quarter radian): a few
//! tolerances out of an ordinary crossing, the touch's own width
//! `2√(ε/κ)` out of a tangent one, `κ` their relative curvature.

use std::collections::BTreeMap;

use popkern_core::geometry::curve::{CurveEval, CurveOnEdge};
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::{Point3, SurfaceGeometry};
use popkern_core::topology::BRep;

use crate::merge::graph::{EdgeSource, IntersectionGraph};

/// How much farther from the node than its error a bearing is read.
const ERROR_RATIO: f64 = 4.0;

/// The zones of the nodes where shared edges leave a touch: half the
/// greatest distance an arm goes before its bearing can be read (a zone's
/// runs are read at twice its radius).
pub(super) fn touch_zones(graph: &IntersectionGraph, bodies: &[&BRep]) -> BTreeMap<usize, f64> {
    let mut zones: BTreeMap<usize, f64> = BTreeMap::new();
    for he in &graph.half_edges {
        let EdgeSource::Shared {
            face_a,
            face_b,
            operands: [a, b],
        } = he.source
        else {
            continue;
        };
        let surface = |body: usize, face| {
            let sof = bodies.get(body)?.faces.get(face)?.surface.as_ref()?;
            Some(&sof.geometry)
        };
        let (Some(curve), Some(sa), Some(sb)) = (
            he.curve.as_ref(),
            surface(a.index(), face_a),
            surface(b.index(), face_b),
        ) else {
            continue;
        };
        for node in [he.origin, graph.half_edges[he.twin].origin] {
            let at = graph.nodes[node].position;
            if let Some(d) = bearing_distance(curve, at, (sa, sb), graph.linear) {
                let z = zones.entry(node).or_insert(0.0);
                *z = z.max(0.5 * d);
            }
        }
    }
    zones
}

/// How far along `curve` from its end at `node` the bearing can be read,
/// where the surfaces `pair` are near tangent there; `None` where they
/// cross plainly, or stay near tangent all along it.
fn bearing_distance(
    curve: &CurveOnEdge,
    node: Point3,
    pair: (&SurfaceGeometry, &SurfaceGeometry),
    linear: f64,
) -> Option<f64> {
    let end = |t: f64| curve.geometry.point_at(t).distance_to(&node);
    let (from, to) = if end(curve.t_start) <= end(curve.t_end) {
        (curve.t_start, curve.t_end)
    } else {
        (curve.t_end, curve.t_start)
    };
    let at = |s: f64| curve.geometry.point_at(from + (to - from) * s);
    let read = |s: f64| -> Option<bool> {
        let p = at(s);
        let normal = |g: &SurfaceGeometry| {
            let (u, v) = g.closest_point(&p)?;
            g.normal_at(u, v).normalized()
        };
        let sin = normal(pair.0)?.cross(&normal(pair.1)?).length();
        Some(sin * p.distance_to(&node) >= ERROR_RATIO * linear)
    };
    let length: f64 = (0..8)
        .map(|k| at(f64::from(k) / 8.0).distance_to(&at(f64::from(k + 1) / 8.0)))
        .sum();
    // A crossing at 30 degrees or more can be read here.
    let mut near = 2.0 * ERROR_RATIO * linear / length.max(f64::MIN_POSITIVE);
    if near >= 0.5 || read(near)? {
        return None;
    }
    let mut far = near;
    while !read(far)? {
        near = far;
        far *= 2.0;
        if far >= 0.5 {
            return None;
        }
    }
    for _ in 0..4 {
        let mid = 0.5 * (near + far);
        if read(mid)? {
            far = mid;
        } else {
            near = mid;
        }
    }
    Some(at(far).distance_to(&node))
}

#[cfg(test)]
#[path = "touch_zone_tests.rs"]
mod tests;
