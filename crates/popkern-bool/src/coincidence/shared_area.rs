//! Where the area two faces share ends.
//!
//! Two faces that are one place share an area bounded by edges of theirs: a
//! stretch of one's edge lying inside the other. Past it the other body's
//! surface goes its own way, so the stretch cuts the face it lies in, just
//! as a crossing does. On a plane those stretches are found with every other
//! edge lying in a face ([`crate::intersect_edge_in_face`]); this module
//! finds them on curved faces, and tells them from a mere touch.
//!
//! A rounded box's faces run into each other without a crease, so there the
//! shared area ends along curves the two bodies' surfaces are tangent along.
//! Read alone such a curve is a touch, which bounds nothing and leaves the
//! arrangement; two rounded boxes slid along each other then met in no curve
//! at all, and the boolean could not tell how they lay (PK-1466).

use popkern_core::geometry::curve::{CurveEval, closest_point_in_window};
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{CurveOnEdge, Point3};
use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use super::types::CoincidenceMap;
use crate::intersect::IntersectionRecord;
use crate::intersect_edge_in_face::{covered, edge_record};
use crate::intersect_edge_in_face_spans::curved_spans;

/// Points a stretch is compared with a record at.
const STATIONS: usize = 16;

/// An edge of a face, from the face's own side.
struct Side<'a> {
    fin: HalfEdgeHandle,
    curve: &'a CurveOnEdge,
    /// The face across it, when it is another one.
    across: Option<FaceHandle>,
}

/// The edges round `face` that have a curve.
fn sides(brep: &BRep, face: FaceHandle) -> Vec<Side<'_>> {
    let mut out = Vec::new();
    let Some(data) = brep.faces.get(face) else {
        return out;
    };
    for l in std::iter::once(data.outer_loop).chain(data.inner_loops.iter().copied()) {
        let Some(start) = brep.loops.get(l).map(|l| l.half_edge) else {
            continue;
        };
        let mut fin = start;
        for _ in 0..=brep.half_edges.len() {
            let Some(at) = brep.half_edges.get(fin) else {
                break;
            };
            if let Some(curve) = brep.edges.get(at.edge).and_then(|e| e.curve.as_ref()) {
                let mate = at.mate();
                let across = mate
                    .and_then(|m| brep.half_edges.get(m))
                    .and_then(|m| brep.loops.get(m.loop_))
                    .map(|l| l.face)
                    .filter(|&g| g != face);
                out.push(Side {
                    // The fin on the face across: its image is that face's.
                    fin: mate.unwrap_or(fin),
                    curve,
                    across,
                });
            }
            fin = at.next;
            if fin == start {
                break;
            }
        }
    }
    out
}

fn is_plane(brep: &BRep, face: FaceHandle) -> bool {
    match brep.faces.get(face).and_then(|f| f.surface.as_ref()) {
        Some(s) => match &s.geometry {
            SurfaceGeometry::Plane { .. } => true,
            SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Nurbs(_)
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_) => false,
        },
        None => false,
    }
}

/// Append the records along which the curved shared areas of `map` end and
/// no solver delivered.
pub(crate) fn recover_curved_ends(
    (a, b): (&BRep, &BRep),
    map: &CoincidenceMap,
    records: &mut Vec<IntersectionRecord>,
    tolerance: &Tolerance,
) {
    if !enabled(Mechanism::SharedAreaEnds) {
        return;
    }
    let mut found: Vec<IntersectionRecord> = Vec::new();
    for o in &map.face_overlaps {
        for (x_is_a, x, own, y, on) in [
            (true, a, o.face_a, b, o.face_b),
            (false, b, o.face_b, a, o.face_a),
        ] {
            if is_plane(y, on) {
                continue;
            }
            for side in sides(x, own) {
                // Across a seam or a free edge the shared area does not end.
                let Some(g) = side.across else {
                    continue;
                };
                let pair = |g: FaceHandle| if x_is_a { (g, on) } else { (on, g) };
                let (face_a, face_b) = pair(g);
                // Where the face across is one place with `on` too, each has
                // its own part of `on`, and the edge divides them: said once,
                // from the first of the two.
                if map.holds(face_a, face_b) && g < own {
                    continue;
                }
                let window = (
                    side.curve.t_start.min(side.curve.t_end),
                    side.curve.t_start.max(side.curve.t_end),
                );
                for span in curved_spans(&side.curve.geometry, window, y, on, tolerance) {
                    let stations = stations(side.curve, span);
                    if covered(records, face_a, face_b, &stations, tolerance)
                        || covered(&found, face_a, face_b, &stations, tolerance)
                    {
                        continue;
                    }
                    let record =
                        edge_record(x, g, side.fin, y, on, side.curve, span, x_is_a, tolerance);
                    if popkern_core::trace::trace_enabled("boolean") {
                        eprintln!(
                            "  [shared-area] ({face_a:?},{face_b:?}) ends along {span:?}: {}",
                            if record.is_some() {
                                "record"
                            } else {
                                "no image"
                            }
                        );
                    }
                    found.extend(record);
                }
            }
        }
    }
    records.extend(found);
}

fn stations(curve: &CurveOnEdge, (t0, t1): (f64, f64)) -> Vec<Point3> {
    (0..=STATIONS)
        .map(|k| {
            curve
                .geometry
                .point_at(t0 + (t1 - t0) * k as f64 / STATIONS as f64)
        })
        .collect()
}

/// Whether an area two faces share ends along `record`: it runs along an
/// edge between one of its faces and a face that is one place with the
/// other.
pub(crate) fn ends_shared_area(
    record: &IntersectionRecord,
    (a, b): (&BRep, &BRep),
    map: &CoincidenceMap,
    tolerance: &Tolerance,
) -> bool {
    if map.is_empty() || !enabled(Mechanism::SharedAreaEnds) {
        return false;
    }
    let curve = &record.curve.curve_3d;
    let (t0, t1) = curve.parameter_range();
    let reach = tolerance.linear_reach();
    let runs_along = |edge: &CurveOnEdge| {
        let window = (edge.t_start.min(edge.t_end), edge.t_start.max(edge.t_end));
        (0..=STATIONS).all(|k| {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / STATIONS as f64);
            let t = closest_point_in_window(&edge.geometry, &p, window.0, window.1);
            edge.geometry.point_at(t).distance_to(&p) <= reach
        })
    };
    [(true, a, record.face_a), (false, b, record.face_b)]
        .into_iter()
        .any(|(x_is_a, x, own)| {
            sides(x, own).iter().any(|side| {
                side.across.is_some_and(|g| {
                    let one = if x_is_a {
                        map.holds(g, record.face_b)
                    } else {
                        map.holds(record.face_a, g)
                    };
                    one && runs_along(side.curve)
                })
            })
        })
}
