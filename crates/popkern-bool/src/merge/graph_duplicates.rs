//! Removal of operand edges duplicated by a shared intersection edge
//! (split from `graph_split.rs` under the file-size ratchet).
//!
//! After `split_edges_at_shared_nodes`, an operand edge segment may
//! connect the same pair of nodes as a shared intersection curve on
//! the same face — a coplanar overlap's record running along the
//! operand's own boundary. The walk cannot distinguish the two, so the
//! operand duplicate is removed.
//!
//! A duplicate is the SAME CURVE, not merely the same endpoints. Two
//! distinct curves can join one node pair: on a flush cap of two
//! overlapping cylinders, the cap's outer rim arc and the other
//! cylinder's arc inside the cap both run between the two wall
//! junctions. Removing the rim arc as a "duplicate" left the cap with
//! only its lens to walk — the crescent never became a fragment and
//! the two-cylinder union served a zero-volume body (measured).
//! Endpoint coincidence stays exact; curve coincidence is tested at
//! the operand segment's midpoint against the shared curve, whose
//! parameterization may differ (a fitted record against an exact
//! rational arc), so the test is a point-to-curve distance.
//!
//! The removal is per face: the operand edge's other face may carry no
//! such record and keeps its half. The graph records each removal
//! (`duplicate_of`) so consumers that need edge identity across faces
//! (the cell complex) see the surviving half and the record as one
//! edge.

use popkern_core::answer::Answer;
use popkern_core::geometry::Point3;
use popkern_core::geometry::close_call::closer_than;
use popkern_core::geometry::curve::{CurveEval, CurveOnEdge};

use super::graph::{EdgeSource, IntersectionGraph};

/// Endpoint coincidence: both curves end at the same graph nodes.
const ENDPOINT_TOL: f64 = 1e-10;

/// Curve coincidence: the operand segment's midpoint lies within this
/// fraction of the segment's extent from the shared curve. Generous
/// against record fit slop; distinct curves through one node pair
/// separate by a sizeable fraction of the chord.
const MIDPOINT_FRACTION: f64 = 0.05;

/// Remove non-shared half-edges that duplicate a shared half-edge on
/// the same face: same end nodes AND the same curve (see the module
/// docs).
pub(crate) fn remove_collinear_duplicates(graph: &mut IntersectionGraph, linear: f64) {
    let mut to_remove: Vec<(usize, usize)> = Vec::new();
    let mut seam_substitutes: Vec<(super::graph::FaceRef, usize)> = Vec::new();
    let mut withdrawn = Vec::new();

    for (face, he_indices) in &graph.face_edges {
        let ends = |idx: usize| -> (Point3, Point3) {
            let he = &graph.half_edges[idx];
            (
                graph.nodes[he.origin].position,
                graph.nodes[graph.half_edges[he.twin].origin].position,
            )
        };
        let shared: Vec<usize> = he_indices
            .iter()
            .copied()
            .filter(|&idx| matches!(graph.half_edges[idx].source, EdgeSource::Shared { .. }))
            .collect();
        if shared.is_empty() {
            continue;
        }

        for &idx in he_indices {
            if matches!(graph.half_edges[idx].source, EdgeSource::Shared { .. }) {
                continue;
            }
            let (p0, p1) = ends(idx);
            // Adaptive squared-distance predicate: the decision is
            // order-independent at the tolerance boundary.
            let close = |a: &Point3, b: &Point3| -> bool {
                closer_than(a, b, ENDPOINT_TOL) == Answer::Known(true)
            };
            let dup_of = shared.iter().copied().find(|&s| {
                let (sp0, sp1) = ends(s);
                let same_ends = (close(&sp0, &p0) && close(&sp1, &p1))
                    || (close(&sp0, &p1) && close(&sp1, &p0));
                same_ends && same_curve(curve_of(graph, idx), curve_of(graph, s), (p0, p1), linear)
            });
            if let Some(s) = dup_of {
                to_remove.push((idx, s));
                // The operand edge was this face's SEAM (both halves
                // on the face): the record now carries the seam, and
                // the chart must give it two border copies, not treat
                // it as an interior cut (PK-750).
                let twin = graph.half_edges[idx].twin;
                if graph.half_edges[twin].face.as_ref() == Some(face) {
                    seam_substitutes.push((*face, s));
                } else if let Some(other) = record_other_face(graph, s, face) {
                    // As for a common block: the record's half running
                    // against the piece lies off the face (PK-1150).
                    withdrawn.push((*face, running_against(graph, idx, s), other));
                }
            }
        }
    }

    mark_duplicates(graph, &to_remove, seam_substitutes);
    withdraw(graph, withdrawn);
}

/// The face of record pair `s` other than `face`, which must be one of
/// its two; `None` for a pair whose faces do not tell them apart.
fn record_other_face(
    graph: &IntersectionGraph,
    s: usize,
    face: &super::graph::FaceRef,
) -> Option<super::graph::FaceRef> {
    use super::graph::FaceRef;
    let EdgeSource::Shared {
        face_a,
        face_b,
        operands: [oa, ob],
    } = graph.half_edges[s].source
    else {
        return None;
    };
    let (ra, rb) = (
        FaceRef {
            operand: oa,
            face: face_a,
        },
        FaceRef {
            operand: ob,
            face: face_b,
        },
    );
    match (ra == *face, rb == *face) {
        (true, false) => Some(rb),
        (false, true) => Some(ra),
        _ => None,
    }
}

/// Mark each `(operand half-edge, shared half-edge)` of `pairs` as one
/// edge: the operand half leaves its face's edge list and its node's
/// outgoing fan, and `duplicate_of` records the shared half that
/// replaces it. `seams` names the faces whose seam a shared half
/// now carries.
fn mark_duplicates(
    graph: &mut IntersectionGraph,
    pairs: &[(usize, usize)],
    seams: Vec<(super::graph::FaceRef, usize)>,
) {
    for (face, s) in seams {
        let twin = graph.half_edges[s].twin;
        graph.seam_substitutes.insert((face, s));
        graph.seam_substitutes.insert((face, twin));
    }
    for &(idx, s) in pairs {
        graph.duplicate_of.insert(idx, s);
        if let Some(f) = graph.half_edges[idx].face
            && let Some(edges) = graph.face_edges.get_mut(&f)
        {
            edges.retain(|&e| e != idx);
        }
        let origin = graph.half_edges[idx].origin;
        graph.nodes[origin].outgoing.retain(|&e| e != idx);
        graph.half_edges[idx].face = None;
    }
}

/// Drop the operand pieces of the vertex table's common blocks
/// (`VertexTable::record_edge_blocks`): on the face of the edge's
/// operand the record lies on, the piece of the edge between the
/// block's two vertices is the record's piece there, one edge. The
/// table decided the coincidence (pave blocks within their vertices'
/// tolerances along their shrunk ranges); this only finds the two
/// graph pieces, by their end nodes (within `tolerance` of the
/// anchors). A block whose pieces the graph does not hold is left
/// alone. Returns the pieces dropped.
pub(crate) fn remove_common_block_duplicates(
    graph: &mut IntersectionGraph,
    blocks: &[crate::tolerance_zone::table::RecordEdgeBlock],
    records: &[crate::intersect::IntersectionRecord],
    tolerance: f64,
) -> usize {
    use super::graph::{FaceRef, Operand};
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut seams = Vec::new();
    // (face, record half-edge, the record's other face): a half-edge
    // withdrawn from the face's walk.
    let mut withdrawn = Vec::new();
    for block in blocks {
        let Some(record) = records.get(block.record) else {
            continue;
        };
        let (Some(na), Some(nb)) = (
            graph.find_node(&block.ends[0], tolerance),
            graph.find_node(&block.ends[1], tolerance),
        ) else {
            continue;
        };
        let face = FaceRef {
            operand: if block.operand == 0 {
                Operand::A
            } else {
                Operand::B
            },
            face: if block.operand == 0 {
                record.face_a
            } else {
                record.face_b
            },
        };
        let Some(list) = graph.face_edges.get(&face) else {
            continue;
        };
        let joins = |i: usize| {
            let he = &graph.half_edges[i];
            let (o, t) = (he.origin, graph.half_edges[he.twin].origin);
            (o, t) == (na, nb) || (o, t) == (nb, na)
        };
        // Two pieces of a closed curve join the same two vertices: which of
        // them the edge's piece is, their curves say.
        let shared = list.iter().copied().filter(|&i| {
            matches!(graph.half_edges[i].source,
                EdgeSource::Shared { face_a, face_b, .. }
                    if face_a == record.face_a && face_b == record.face_b)
                && joins(i)
        });
        let shared: Vec<usize> = shared.collect();
        // Every piece of the edge there lying on the record's piece:
        // both halves of a seam lie on the face, and the record carries
        // the seam now (PK-750); the other arc of a rim split at the
        // block's two vertices joins them too and is not the block.
        let (p0, p1) = (graph.nodes[na].position, graph.nodes[nb].position);
        let pieces: Vec<(usize, usize)> = list
            .iter()
            .copied()
            .filter_map(|i| {
                let of_edge = match graph.half_edges[i].source {
                    EdgeSource::Original(o, e)
                    | EdgeSource::Split {
                        operand: o,
                        original: e,
                    } => block.operand == o.index() && e == block.edge,
                    EdgeSource::Shared { .. } => false,
                };
                let along = |s: &usize| {
                    same_curve(curve_of(graph, i), curve_of(graph, *s), (p0, p1), tolerance)
                };
                let s = (of_edge && joins(i)).then(|| shared.iter().copied().find(along))??;
                Some((i, s))
            })
            .collect();
        let other = if block.operand == 0 {
            FaceRef {
                operand: Operand::B,
                face: record.face_b,
            }
        } else {
            FaceRef {
                operand: Operand::A,
                face: record.face_a,
            }
        };
        for (idx, s) in pieces {
            if pairs.iter().any(|&(i, _)| i == idx) {
                continue;
            }
            pairs.push((idx, s));
            let twin = graph.half_edges[idx].twin;
            if graph.half_edges[twin].face == Some(face) {
                seams.push((face, s));
                continue;
            }
            // The piece bounds the face on one side only: the record's
            // half-edge running against it lies off the face, beyond
            // its boundary, and walked there it closes a phantom loop
            // (measured: a ring flush on a shaft, turned, walked the
            // shaft's end disc out and back along the record on its
            // rim, a doubled ring the radial order could not place).
            withdrawn.push((face, running_against(graph, idx, s), other));
        }
    }
    let n = pairs.len();
    mark_duplicates(graph, &pairs, seams);
    withdraw(graph, withdrawn);
    n
}

/// The half of record pair `s` running against operand piece `idx`
/// (which it duplicates): by their end nodes, or for a closed pair
/// (both ends one node) along the curves.
fn running_against(graph: &IntersectionGraph, idx: usize, s: usize) -> usize {
    let ts = graph.half_edges[s].twin;
    let closed = graph.half_edges[s].origin == graph.half_edges[ts].origin;
    let along = match (
        closed,
        quarter_along(graph, idx),
        quarter_along(graph, s),
        quarter_along(graph, ts),
    ) {
        (true, Some(p), Some(q), Some(r)) => {
            if p.distance_to(&q) <= p.distance_to(&r) {
                s
            } else {
                ts
            }
        }
        _ if graph.half_edges[s].origin == graph.half_edges[idx].origin => s,
        _ => ts,
    };
    graph.half_edges[along].twin
}

/// Take each `(face, record half-edge, the record's other face)` out
/// of the face's walk: the half runs against an operand piece that
/// bounds the face on one side only, so it lies off the face.
fn withdraw(
    graph: &mut IntersectionGraph,
    withdrawn: Vec<(super::graph::FaceRef, usize, super::graph::FaceRef)>,
) {
    for (face, h, other) in withdrawn {
        if let Some(list) = graph.face_edges.get_mut(&face) {
            list.retain(|&e| e != h);
        }
        if graph.half_edges[h].face == Some(face) {
            graph.half_edges[h].face = Some(other);
        }
    }
}

/// The point a quarter of the way along half-edge `idx` of a CLOSED
/// pair as it runs: its forward half-edge runs the curve window from
/// `t_start` to `t_end`, the twin against it (graph build registers a
/// closed edge's sides by that window, its two ends being one node).
/// An open pair's direction is its end nodes'.
fn quarter_along(graph: &IntersectionGraph, idx: usize) -> Option<Point3> {
    let he = &graph.half_edges[idx];
    let (c, forward) = match he.curve.as_ref() {
        Some(c) => (c, true),
        None => (graph.half_edges[he.twin].curve.as_ref()?, false),
    };
    let (a, b) = if forward {
        (c.t_start, c.t_end)
    } else {
        (c.t_end, c.t_start)
    };
    Some(c.geometry.point_at(a + 0.25 * (b - a)))
}

/// The curve of half-edge `idx`, read from its twin when the pair
/// stores it on one side only (shared record pairs do).
fn curve_of(graph: &IntersectionGraph, idx: usize) -> Option<&CurveOnEdge> {
    let he = &graph.half_edges[idx];
    he.curve
        .as_ref()
        .or_else(|| graph.half_edges[he.twin].curve.as_ref())
}

/// Whether the operand segment `operand` (ending at `p0`, `p1`) lies
/// on the shared curve `shared`. Without a curve on either side the
/// endpoint match alone decides (the historical straight-segment
/// contract).
///
/// The band is the smaller of the chord fraction and 100 × linear: fit
/// slop scales with the model tolerance, while a THIN lens is still
/// two curves (measured, PK-758: a boss rising 0.5 above a ring's notch
/// edge over a 13-long chord sat inside 5% of the chord, the notch edge
/// was removed as a "duplicate" of the boss record, and the ring wall's
/// walk lost a boundary piece).
fn same_curve(
    operand: Option<&CurveOnEdge>,
    shared: Option<&CurveOnEdge>,
    (p0, p1): (Point3, Point3),
    linear: f64,
) -> bool {
    let (Some(operand), Some(shared)) = (operand, shared) else {
        return true;
    };
    let mid = operand
        .geometry
        .point_at(0.5 * (operand.t_start + operand.t_end));
    let extent = p0.distance_to(&p1).max(mid.distance_to(&p0));
    let band = (MIDPOINT_FRACTION * extent).min(100.0 * linear);
    distance_to_piece(shared, &mid) <= band
}

/// The distance from `p` to the PIECE of `curve` over its own
/// parameter window, not to its whole carrier. A record on a rim circle
/// carries the full circle with a window `[0.75, 1.25]`. Projecting onto
/// the carrier put the rim's OTHER arc (same end nodes, the far side of
/// the circle) at distance 0, so a box whose caps are flush with a
/// rod's dropped the rod's far rim arc as a "duplicate" and lost half
/// its wall (PK-750).
fn distance_to_piece(curve: &CurveOnEdge, p: &Point3) -> f64 {
    closest_on_piece(curve, p).1
}

/// The closest point of `curve`'s PIECE (its own parameter window) to
/// `p`: `(t, distance)`. Dense samples over the window seed a Newton
/// refinement clamped to it.
///
/// A CLOSED piece (a full rim circle, window [0, 2π]) has two window
/// ends at one point: a foot just short of the closing end tied with
/// the opening end's sample, Newton from t = 0 stepped negative and
/// was clamped back, and the piece read 0.30 away from a point lying
/// on it (PK-777: the periodic boundary-substitute resolver then kept
/// both directions of a rim record and the wall's chart declined).
/// Both ends seed the polish there.
pub(crate) fn closest_on_piece(curve: &CurveOnEdge, p: &Point3) -> (f64, f64) {
    const SAMPLES: usize = 32;
    let (lo, hi) = (
        curve.t_start.min(curve.t_end),
        curve.t_start.max(curve.t_end),
    );
    let at = |t: f64| curve.geometry.point_at(t).distance_to(p);
    let mut t = lo;
    let mut best = at(lo);
    for k in 1..=SAMPLES {
        let s = lo + (hi - lo) * k as f64 / SAMPLES as f64;
        let d = at(s);
        if d < best {
            (t, best) = (s, d);
        }
    }
    let polish = |mut t: f64, mut best: f64| -> (f64, f64) {
        for _ in 0..8 {
            let diff = curve.geometry.point_at(t) - *p;
            let d1 = curve.geometry.derivative_at(t, 1);
            let fp = d1.dot(&d1) + diff.dot(&curve.geometry.derivative_at(t, 2));
            if fp.abs() < 1e-30 {
                break;
            }
            let next = (t - diff.dot(&d1) / fp).clamp(lo, hi);
            let d = at(next);
            if d >= best {
                break;
            }
            (t, best) = (next, d);
        }
        (t, best)
    };
    let found = polish(t, best);
    let closed = hi > lo
        && curve
            .geometry
            .point_at(lo)
            .distance_to(&curve.geometry.point_at(hi))
            <= 1e-12 * (popkern_core::tuned_scale() + p.distance_to(&curve.geometry.point_at(lo)));
    if closed && (t == lo || t == hi) {
        let other = if t == lo { hi } else { lo };
        let alt = polish(other, at(other));
        if alt.1 < found.1 {
            return alt;
        }
    }
    found
}

#[cfg(test)]
#[path = "graph_duplicates_tests.rs"]
mod tests;
