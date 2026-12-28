//! Each kind of sliver's cure, of Euler operators alone.

use popkern_core::error::CoreError;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::tolerance_policy::Touched;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle};

use super::measure::{Measured, foot_on, tips};
use super::{Sliver, SliverKind, SliverLeft};

/// The most a cure may loosen an edge to, in resolutions: the sliver's width
/// and the measure's margin.
const MOST_STAMPED: f64 = 4.0;

/// `brep` without `sliver`: the cure of its kind on a copy, with what hung
/// off the edges it moved made again, checked.
pub(super) fn cure(
    brep: &BRep,
    sliver: &Sliver,
    tolerance: &Tolerance,
) -> Result<BRep, SliverLeft> {
    let mut body = brep.clone();
    let mark = body.journal_mark();
    let made = match sliver.kind {
        SliverKind::LongEdge => zip(&mut body, sliver.face, tolerance),
        SliverKind::ShortEdge(edge) => contract(&mut body, edge),
        SliverKind::Ring => bridge(&mut body, sliver.face, tolerance),
        SliverKind::Thin => shrink(&mut body, sliver.face),
    };
    if let Err(why) = made {
        if popkern_core::trace::trace_enabled("boolean") {
            eprintln!(
                "  [sliver] {:?} of {:?} left: {why}",
                sliver.kind, sliver.face
            );
        }
        return Err(SliverLeft::NoCure);
    }
    body.recompute_pcurves_where_missing()
        .map_err(|_| SliverLeft::CheckFailed)?;
    let touched = Touched::since(&body, &mark);
    let settled = body.settle_tolerances(&touched);
    // What moved, moved by the limit at most: an edge that now needs more
    // lies on a face it has no business on.
    let most = MOST_STAMPED * tolerance.linear();
    let strayed = |&e: &EdgeHandle| {
        let stamp = |b: &BRep| b.edges.get(e).and_then(|e| e.tolerance).unwrap_or(0.0);
        stamp(&body) > most.max(stamp(brep))
    };
    if settled.raised_edges.iter().any(strayed) || body.validate().is_err() {
        return Err(SliverLeft::CheckFailed);
    }
    Ok(body)
}

fn refuse<T>(reason: &str) -> Result<T, CoreError> {
    Err(CoreError::PreconditionFailed(reason.into()))
}

/// The faces round the two ends of `edge`: contracting it moves an end of
/// every edge there.
pub(super) fn faces_at_ends(brep: &BRep, edge: EdgeHandle) -> Vec<FaceHandle> {
    let ends = brep
        .edge_vertices(edge)
        .map_or([None; 2], |(a, b)| [Some(a), Some(b)]);
    let fins = brep.half_edges.iter();
    let there = fins.filter(|(_, h)| ends.contains(&Some(h.origin)));
    let mut faces: Vec<FaceHandle> = there.filter_map(|(h, _)| brep.fin_face(h)).collect();
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// A short edge becomes a vertex; the loose end of a spur goes with it.
fn contract(body: &mut BRep, edge: EdgeHandle) -> Result<(), CoreError> {
    let Some(fin) = body.edges.get(edge).map(|e| e.half_edge) else {
        return refuse("the edge is gone");
    };
    let mate = body.require_mate(fin)?;
    if body.half_edges[fin].next == mate {
        return body.kev(fin).map(|_| ());
    }
    if body.half_edges[mate].next == fin {
        return body.kev(mate).map(|_| ());
    }
    body.kve(fin).map(|_| ())
}

/// A face between two edges of one pair of vertices goes, and one of the
/// edges with it: the other bounds the faces on both sides. The curve kept
/// is the one that is exact, where only one is.
fn close(body: &mut BRep, fins: [HalfEdgeHandle; 2]) -> Result<EdgeHandle, CoreError> {
    let exact = |h: HalfEdgeHandle| {
        let edge = body.edges.get(body.half_edges[h].edge);
        edge.and_then(|e| e.curve.as_ref())
            .is_none_or(|c| match c.geometry {
                CurveGeometry::Line { .. }
                | CurveGeometry::Circle { .. }
                | CurveGeometry::Arc { .. }
                | CurveGeometry::Ellipse { .. }
                | CurveGeometry::Parabola { .. }
                | CurveGeometry::Hyperbola { .. } => true,
                CurveGeometry::Nurbs(_) => false,
            })
    };
    let [goes, stays] = if exact(fins[0]) && !exact(fins[1]) {
        [fins[1], fins[0]]
    } else {
        fins
    };
    let across = body.require_mate(goes)?;
    let Some(heir) = body.fin_face(across) else {
        return refuse("no face across the edge that goes");
    };
    // The face it leaves has its own origin still: what is gone was none of
    // it.
    let origin = body.origin(heir.into());
    body.kef(across)?;
    body.set_origin(heir, origin);
    body.set_fin_pcurve(stays, None);
    Ok(body.half_edges[stays].edge)
}

/// A face whose two sides lie along each other goes, side joined to side
/// from one tip to the other: the next corner of either side is joined with
/// its place on the other, and the piece behind it closed.
fn zip(body: &mut BRep, face: FaceHandle, tolerance: &Tolerance) -> Result<(), CoreError> {
    shrink_edges(body, face, tolerance)?;
    let outer = body.faces[face].outer_loop;
    let fins = body.loop_cycle(outer);
    let Some((from, _)) = tips(body, &fins) else {
        return refuse("a face of one vertex has no two sides");
    };
    zip_from(body, fins[from], tolerance)
}

/// Contracts the edges of `face` no longer than the tolerance: its short
/// ends, for one.
fn shrink_edges(body: &mut BRep, face: FaceHandle, tolerance: &Tolerance) -> Result<(), CoreError> {
    for edge in body.face_edges(face) {
        let short = Measured::of(body, &[])
            .short_edge(edge, &[], tolerance)
            .is_some();
        if short && body.loop_cycle(body.faces[face].outer_loop).len() > 2 {
            contract(body, edge)?;
        }
    }
    Ok(())
}

/// Two faces lie across `fins`: with one on both sides, closing them would
/// leave it slit.
fn part_two_faces(body: &BRep, fins: [HalfEdgeHandle; 2]) -> Result<(), CoreError> {
    let across = |h: HalfEdgeHandle| body.half_edges[h].mate().and_then(|m| body.fin_face(m));
    match fins.map(across) {
        [Some(a), Some(b)] if a != b => Ok(()),
        _ => refuse("one face lies on both sides"),
    }
}

/// [`zip`] from the vertex `first` leaves.
fn zip_from(
    body: &mut BRep,
    mut first: HalfEdgeHandle,
    tolerance: &Tolerance,
) -> Result<(), CoreError> {
    // Every step takes one fin off the loop.
    for _ in 0..=body.half_edges.len() {
        let last = body.half_edges[first].prev;
        let onward = body.half_edges[first].next;
        if onward == last {
            part_two_faces(body, [first, last])?;
            close(body, [first, last])?;
            return Ok(());
        }
        // The nearer of the two next corners, and its place on the other
        // side.
        let (ahead, behind) = (body.half_edges[onward].origin, body.half_edges[last].origin);
        let near = |p: &Point3, side: HalfEdgeHandle| {
            let foot = foot_on(body, body.half_edges[side].edge, p);
            tolerance.within_linear(foot.distance_to(p)).then_some(foot)
        };
        let ahead_at = body.vertices[ahead].position;
        let behind_at = body.vertices[behind].position;
        let level = tolerance.within_linear(ahead_at.distance_to(&behind_at));
        let (on_last, on_first) = (near(&ahead_at, last), near(&behind_at, first));
        // The fin that leaves the matched place on the far side.
        let place = if level {
            last
        } else if let Some(foot) = on_last {
            body.split_edge_at_point(body.half_edges[last].edge, foot, tolerance)?;
            body.half_edges[first].prev
        } else if let Some(foot) = on_first {
            body.split_edge_at_point(body.half_edges[first].edge, foot, tolerance)?;
            first = body.half_edges[last].next;
            last
        } else {
            return refuse("a corner of one side has no place on the other");
        };
        let onward = body.half_edges[first].next;
        let joined = body.mef(onward, place)?;
        // The rest of the face starts where the join was.
        body.kve(joined.half_edge)?;
        part_two_faces(body, [first, place])?;
        close(body, [first, place])?;
        first = onward;
    }
    refuse("the two sides never closed")
}

/// A band between two loops goes: the loops joined at one place make it a
/// face that runs round and back.
fn bridge(body: &mut BRep, face: FaceHandle, tolerance: &Tolerance) -> Result<(), CoreError> {
    let (outer, inner) = match body.faces[face].inner_loops[..] {
        [inner] => (body.faces[face].outer_loop, inner),
        _ => return refuse("a band has two loops"),
    };
    let start = body.loops[outer].half_edge;
    let from = body.half_edges[start].origin;
    let at = body.vertices[from].position;
    let fins = body.loop_cycle(inner);
    let near = |&h: &HalfEdgeHandle| {
        let foot = foot_on(body, body.half_edges[h].edge, &at);
        (foot.distance_to(&at), foot, h)
    };
    let best = fins.iter().map(near).min_by(|a, b| a.0.total_cmp(&b.0));
    let Some((_, foot, over)) = best.filter(|b| tolerance.within_linear(b.0)) else {
        return refuse("the band is wider than the tolerance at its start");
    };
    // The fin of the other loop that leaves the place.
    let leaving = |body: &BRep| {
        let origin = |h: &HalfEdgeHandle| body.vertices[body.half_edges[*h].origin].position;
        let mut fins = body.loop_cycle(inner).into_iter();
        fins.find(|h| tolerance.within_linear(origin(h).distance_to(&foot)))
    };
    let landing = match leaving(body) {
        Some(there) => there,
        None => {
            body.split_edge_at_point(body.half_edges[over].edge, foot, tolerance)?;
            let made = leaving(body);
            made.ok_or_else(|| CoreError::PreconditionFailed("no vertex made".into()))?
        }
    };
    let joined = body.mekr(start, landing)?;
    body.kve(joined.half_edge)?;
    zip_from(body, start, tolerance)
}

/// A face under the limit every way becomes a vertex: its edges contract
/// until two are left, one goes with the face, and the other contracts.
fn shrink(body: &mut BRep, face: FaceHandle) -> Result<(), CoreError> {
    let outer = body.faces[face].outer_loop;
    if !body.faces[face].inner_loops.is_empty() {
        return refuse("a speck with a hole in it");
    }
    if let [only] = body.loop_cycle(outer)[..] {
        // A disc: its rim is cut in two first.
        let curve = body.edges[body.half_edges[only].edge].curve.as_ref();
        let Some(half) = curve.map(|c| 0.5 * (c.t_start + c.t_end)) else {
            return refuse("a rim with no curve");
        };
        body.split_edge(body.half_edges[only].edge, half)?;
    }
    for _ in 0..body.half_edges.len() {
        let fins = body.loop_cycle(outer);
        if let [a, b] = fins[..] {
            let kept = close(body, [a, b])?;
            return contract(body, kept);
        }
        let Some(&next) = fins.first() else {
            return refuse("an empty loop");
        };
        contract(body, body.half_edges[next].edge)?;
    }
    refuse("the face never closed")
}
