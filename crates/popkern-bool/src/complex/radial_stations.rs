//! Facts about a complex edge's faces the radial order reads.

use popkern_core::geometry::curve::{CurveEval as _, closest_point_in_window};
use popkern_core::geometry::surface::SurfaceOnFace;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::radial_order::{EDGE_STATIONS, crosses_ray};

use super::ids::FinId;
use super::model::{CellComplex, ComplexEdge};

/// Whether a fin's face lies on a plane (its primary owner's surface).
/// A straight edge between planes is ordered at one station: each
/// fin's inward direction n × t is the same along it (on a 48-gon
/// prism's union with a box, 0.24 of the complex's 0.93 ms).
pub(super) fn on_plane(surface: Option<&SurfaceOnFace>) -> bool {
    surface.is_some_and(|s| s.geometry.is_plane())
}

/// How far `fin`'s face reaches from `p` before another of its edges:
/// the distance from `p` to the nearest edge of the face other than the
/// fin's own (infinite for a face bounded by that edge alone). Faces
/// tied at first order are ordered within this reach: a lens between
/// two faces crossing at a small angle is exactly this wide, and beyond
/// it their order is the other crossing's.
pub(super) fn face_clearance(c: &CellComplex, fin: FinId, p: Point3) -> f64 {
    other_edges(c, fin)
        .into_iter()
        .map(|edge| match &edge.curve {
            Some(cv) => {
                let t = closest_point_in_window(&cv.geometry, &p, cv.t_start, cv.t_end);
                cv.geometry.point_at(t).distance_to(&p)
            }
            None => {
                let (a, b) = (
                    c.vertices[edge.start.index()].position,
                    c.vertices[edge.end.index()].position,
                );
                let ab = b - a;
                let k = ((p - a).dot(&ab) / ab.dot(&ab).max(1e-300)).clamp(0.0, 1.0);
                (a + ab * k).distance_to(&p)
            }
        })
        .fold(f64::INFINITY, f64::min)
}

/// How far `fin`'s face runs from `at` straight along `d` before another of
/// its edges ends it.
pub(super) fn face_runs_to(c: &CellComplex, fin: FinId, at: (Point3, Vec3), d: Vec3) -> f64 {
    other_edges(c, fin)
        .into_iter()
        .filter_map(|e| crosses_ray(edge_stations(c, e), at, d))
        .fold(f64::INFINITY, f64::min)
}

/// The edges of `fin`'s face other than its own.
fn other_edges(c: &CellComplex, fin: FinId) -> Vec<&ComplexEdge> {
    let Some(f) = c.fins.get(fin.index()) else {
        return Vec::new();
    };
    let Some(face) = c.faces.get(f.face.index()) else {
        return Vec::new();
    };
    face.loops
        .iter()
        .flat_map(|&l| c.loop_fins(l))
        .map(|g| c.fins[g.index()].edge)
        .filter(|&e| e != f.edge)
        .map(|e| &c.edges[e.index()])
        .collect()
}

/// Points along `edge`: its two ends where it has no curve.
fn edge_stations(c: &CellComplex, edge: &ComplexEdge) -> Vec<Point3> {
    let Some(cv) = &edge.curve else {
        return [edge.start, edge.end]
            .map(|v| c.vertices[v.index()].position)
            .to_vec();
    };
    let at = |k: usize| cv.t_start + (cv.t_end - cv.t_start) * k as f64 / EDGE_STATIONS as f64;
    (0..=EDGE_STATIONS)
        .map(|k| cv.geometry.point_at(at(k)))
        .collect()
}
