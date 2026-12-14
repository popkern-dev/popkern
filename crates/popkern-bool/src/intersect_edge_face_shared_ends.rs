//! Edge-face crossings witnessed by records meeting on the edge (PK-1398).
//!
//! An edge dipping into a face by less than the tolerance lies within it
//! along a stretch, and the edge-face solver reports the stretch, no
//! crossing. The faces either side of the edge dip deeper: each has its own
//! record with the face, and both records end where the edge enters and
//! leaves, two places many tolerances apart. Without a hit there the edge is
//! not split, both records dangle and are dropped, and the lens was served
//! empty (a ball two tolerances into a rounded block across a round's edge,
//! SL-E 14476).
//!
//! Records of an edge's two faces against one face ending at one point of
//! the edge's interior, within the linear reach, are that crossing. Read
//! only where the solver left the edge and the face without a hit; what it
//! placed stays its own. Where the edge stays within the reach of the face
//! from the crossing to one of its ends, that end's vertex is the crossing:
//! a second vertex 1e-6 beside it, the stretch between on the face, made a
//! ring whose fins no order could tell apart (YT-X3 4394).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval, CurveGeometry, closest_point_in_window};
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::intersect::IntersectionRecord;
use crate::intersect_edge_face::EdgeFaceHit;
use crate::intersect_edge_face_zone::faces_of_edge;

/// `hits` with the crossings the ends of `records` witness.
pub(crate) fn with_shared_record_ends(
    mut hits: Vec<EdgeFaceHit>,
    records: &[IntersectionRecord],
    (a, b): (&BRep, &BRep),
    tolerance: &Tolerance,
) -> Vec<EdgeFaceHit> {
    let reach = tolerance.linear_reach();
    let solved: Vec<_> = hits.iter().map(|h| (h.edge, h.face, h.edge_of_a)).collect();
    for edge_of_a in [true, false] {
        let (owner, other) = if edge_of_a { (a, b) } else { (b, a) };
        // Each record as its face on the edge's side, the other's face, its ends.
        let ends: Vec<(FaceHandle, FaceHandle, [Point3; 2])> = records
            .iter()
            .filter(|r| !r.curve.is_closed)
            .map(|r| {
                let (t0, t1) = r.curve.curve_3d.parameter_range();
                let at = |t: f64| r.curve.curve_3d.point_at(t);
                let (mine, theirs) = if edge_of_a {
                    (r.face_a, r.face_b)
                } else {
                    (r.face_b, r.face_a)
                };
                (mine, theirs, [at(t0), at(t1)])
            })
            .collect();
        for edge in owner.edges.keys() {
            let Some((f1, f2)) = faces_of_edge(owner, edge).filter(|(f1, f2)| f1 != f2) else {
                continue;
            };
            let Some(c) = owner.edges.get(edge).and_then(|e| e.curve.as_ref()) else {
                continue;
            };
            let (lo, hi) = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
            let verts = [c.geometry.point_at(lo), c.geometry.point_at(hi)];
            for (_, face, p1) in ends.iter().filter(|e| e.0 == f1) {
                if solved.contains(&(edge, *face, edge_of_a)) {
                    continue;
                }
                let meets = |p: &Point3| {
                    ends.iter()
                        .filter(|e| e.0 == f2 && e.1 == *face)
                        .flat_map(|e| e.2)
                        .any(|q| q.distance_to(p) <= reach)
                };
                for p in p1.iter().filter(|p| meets(p)) {
                    let t_edge = closest_point_in_window(&c.geometry, p, lo, hi);
                    let point = c.geometry.point_at(t_edge);
                    if point.distance_to(p) > reach
                        || verts.iter().any(|v| v.distance_to(&point) <= reach)
                        || hits.iter().any(|h| {
                            (h.edge, h.face, h.edge_of_a) == (edge, *face, edge_of_a)
                                && h.point.distance_to(&point) <= reach
                        })
                    {
                        continue;
                    }
                    let surface = other.faces.get(*face).and_then(|f| f.surface.as_ref());
                    let Some(surface) = surface.map(|s| &s.geometry) else {
                        continue;
                    };
                    let on_face_to =
                        |end: f64| stays_on(&c.geometry, surface, (t_edge, end), reach);
                    if on_face_to(lo) || on_face_to(hi) {
                        continue;
                    }
                    let Some(uv) = surface.closest_point(&point) else {
                        continue;
                    };
                    hits.push(EdgeFaceHit {
                        edge,
                        face: *face,
                        point,
                        t_edge,
                        uv,
                        edge_of_a,
                    });
                }
            }
        }
    }
    hits
}

/// Stations read along an edge by [`stays_on`].
const STATIONS: u32 = 8;

/// Whether `curve` stays within `reach` of `surface` from `t` to `end`, the
/// end read first: an edge leaving the face is most often off it there.
fn stays_on(
    curve: &CurveGeometry,
    surface: &SurfaceGeometry,
    (t, end): (f64, f64),
    reach: f64,
) -> bool {
    (0..STATIONS).all(|k| {
        let p = curve.point_at(end + (t - end) * f64::from(k) / f64::from(STATIONS));
        surface
            .closest_point(&p)
            .is_some_and(|(u, v)| surface.point_at(u, v).distance_to(&p) <= reach)
    })
}
