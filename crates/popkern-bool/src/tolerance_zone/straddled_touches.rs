//! Touches of an edge that are two crossings.
//!
//! An edge dipping into a face by less than the resolution meets it twice, and
//! the edge-face scan, which can't tell the two apart, gives the one place
//! midway. Where the faces' own curves cross the edge there they do tell them
//! apart: each ends where it leaves the face. The touch is then no place of its
//! own. Kept, its zone took in both crossings: one end of a ball's arms at the
//! second joined it, the other was held apart, and the crossing stood in two
//! vertices (corpus SB-V 28253, a ball's seam 83 microns inside the other).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::topology::{EdgeHandle, FaceHandle};

use super::candidates::{CandidateVertex, Incidence, SourceKind};
use super::operands::Operands;

/// Points between two crossings at which the edge is held against the face.
const STATIONS: usize = 8;

/// The edge a hit lies on, with its parameter, and the face it meets.
type Hit = ((usize, EdgeHandle, f64), (usize, FaceHandle));

/// Takes out of `cands` each edge-face hit that curves ending on its edge
/// either side of it stand for, the edge within the hit's radius of the face
/// from one to the other. Gives those crossings back.
pub(super) fn drop_straddled(
    cands: &mut Vec<CandidateVertex>,
    operands: Operands<'_>,
) -> Vec<Point3> {
    let mut crossings = Vec::new();
    let straddled: Vec<bool> = cands
        .iter()
        .map(
            |c| match hit_of(c).and_then(|h| either_side(cands, operands, (c, h))) {
                Some(pair) => {
                    crossings.extend(pair);
                    true
                }
                None => false,
            },
        )
        .collect();
    let mut straddled = straddled.into_iter();
    cands.retain(|_| straddled.next() != Some(true));
    crossings
}

fn hit_of(c: &CandidateVertex) -> Option<Hit> {
    if c.source != SourceKind::EdgeFaceHit {
        return None;
    }
    let edge = c.incidence.iter().find_map(|i| match *i {
        Incidence::Edge { operand, edge, t } => Some((operand, edge, t)),
        Incidence::Vertex { .. } | Incidence::Face { .. } | Incidence::Record { .. } => None,
    })?;
    let face = c.incidence.iter().find_map(|i| match *i {
        Incidence::Face { operand, face, .. } if operand != edge.0 => Some((operand, face)),
        Incidence::Face { .. }
        | Incidence::Vertex { .. }
        | Incidence::Edge { .. }
        | Incidence::Record { .. } => None,
    })?;
    Some((edge, face))
}

/// The nearest curve ends on `hit`'s edge and face before it and after it,
/// where both are there and nothing but the hit's radius parts the edge from
/// the face between them.
fn either_side(
    cands: &[CandidateVertex],
    operands: Operands<'_>,
    (hit, ((operand, edge, t), (fo, face))): (&CandidateVertex, Hit),
) -> Option<[Point3; 2]> {
    // One corner of the edge's own is a place, whatever ends round it.
    let corner = |i: &Incidence| matches!(i, Incidence::Vertex { .. });
    if hit.incidence.iter().any(corner) {
        return None;
    }
    let curve = operands[operand].edges.get(edge)?.curve.as_ref()?;
    let surface = &operands[fo].faces.get(face)?.surface.as_ref()?.geometry;
    let mut sides: [Option<(f64, Point3)>; 2] = [None, None];
    for c in cands
        .iter()
        .filter(|c| c.source == SourceKind::RecordEndpoint)
    {
        let on_face = |i: &Incidence| matches!(i, Incidence::Face { operand, face: f, .. } if (*operand, *f) == (fo, face));
        if c.position.distance_to(&hit.position) <= c.radius + hit.radius
            || !c.incidence.iter().any(on_face)
        {
            continue;
        }
        for i in &c.incidence {
            let Incidence::Edge {
                operand: o,
                edge: e,
                t: s,
            } = *i
            else {
                continue;
            };
            if (o, e) != (operand, edge) {
                continue;
            }
            let side = &mut sides[usize::from(s > t)];
            if side.is_none_or(|(held, _)| (s - t).abs() < (held - t).abs()) {
                *side = Some((s, c.position));
            }
        }
    }
    let [Some((a, before)), Some((b, after))] = sides else {
        return None;
    };
    let rests = (0..=STATIONS).all(|k| {
        let at = curve
            .geometry
            .point_at(a + (b - a) * k as f64 / STATIONS as f64);
        let foot = surface.closest_point(&at);
        foot.is_some_and(|(u, v)| surface.point_at(u, v).distance_to(&at) <= hit.radius)
    });
    rests.then_some([before, after])
}

#[cfg(test)]
#[path = "straddled_touches_tests.rs"]
mod tests;
