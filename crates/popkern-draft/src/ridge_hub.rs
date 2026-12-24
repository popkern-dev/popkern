//! A face the draft consumes into ridges that cross: the drafted faces
//! around it meet in ridges running from its undrafted edges' apexes to
//! one hub (the tangency foundations' draft consumer, design §8.4, F1;
//! foundations plan W6.3).
//!
//! A cross rib drafted until its sides meet below its top: each arm's
//! two sides meet in a ridge, the ridges cross at the centre, and the
//! top face is gone. On the input, the top's loop alternates drafted
//! edges with undrafted ones (the arms' upright ends), and between two
//! drafted edges of different arms lies a reflex corner. The body the
//! draft means has each undrafted edge shrunk to an apex, every corner
//! moved to the hub, and the two edges at each apex one ridge between
//! the faces across them. That topology is made on the input with
//! Euler operators before the draft runs again, as the strip's ridge is
//! (`ridge.rs`, the class with no corners):
//!
//! 1. each undrafted edge is contracted (`kve`): the apexes;
//! 2. while the loop has five or more edges, from a corner `c_a`
//!    through an apex `x` to the next corner `c_b`: the face merges
//!    into the side across `c_a x` (`kef`), an edge `c_b c_a` splits
//!    the rest of the loop off again (`mef`), and the edge is contracted
//!    (`kve`): `x`'s other edge is its ridge, and the loop two shorter;
//! 3. on four edges, `c_a x c_b y`: the face merges into the side
//!    across `c_a x`, an edge `c_b c_a` splits off the triangle
//!    `c_b y c_a`, the triangle merges into the side across `y c_a`,
//!    and the edge is contracted: both apexes keep one ridge.
//!
//! No step leaves a loop under three edges. The draft then places the
//! hub as the drafted faces' common point and each ridge as their
//! meeting, as it places every vertex and edge; where they do not meet
//! at one point the redrafted body fails validation and the draft
//! declines `FaceConsumed`, as before.

use popkern_math::hash::FastHashMap as HashMap;
use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle, LoopHandle, VertexHandle};

/// The half-edges of `lp` in order, or `None` past `cap` steps.
fn ring(brep: &BRep, lp: LoopHandle, cap: usize) -> Option<Vec<HalfEdgeHandle>> {
    let start = brep.loops.get(lp)?.half_edge;
    let mut out = Vec::new();
    let mut he = start;
    loop {
        out.push(he);
        he = brep.half_edges.get(he)?.next;
        if he == start {
            return Some(out);
        }
        if out.len() > cap {
            return None;
        }
    }
}

fn origin(brep: &BRep, he: HalfEdgeHandle) -> Option<VertexHandle> {
    Some(brep.half_edges.get(he)?.origin)
}

/// The face across `he`'s edge.
fn across(brep: &BRep, he: HalfEdgeHandle) -> Option<FaceHandle> {
    let mate = brep.half_edges.get(he)?.mate()?;
    Some(brep.loops.get(brep.half_edges.get(mate)?.loop_)?.face)
}

/// The half-edge of `lp` leaving `v`.
fn leaving(brep: &BRep, lp: LoopHandle, v: VertexHandle, cap: usize) -> Option<HalfEdgeHandle> {
    ring(brep, lp, cap)?
        .into_iter()
        .find(|&h| origin(brep, h) == Some(v))
}

/// `brep` with the consumed `face` collapsed into ridges from its
/// undrafted edges' apexes to one hub, or `None` when the face is not
/// of that class (no inner loops; each undrafted edge between two
/// drafted ones; at least two of them; drafted and undrafted ends
/// alternating once contracted, so every corner lies between two
/// apexes) or an operator declines.
pub(crate) fn collapse_consumed_to_hub(
    brep: &BRep,
    face: FaceHandle,
    drafted: &HashMap<FaceHandle, SurfaceGeometry>,
) -> Option<BRep> {
    let f = brep.faces.get(face)?;
    if !f.inner_loops.is_empty() {
        return None;
    }
    let mut lp = f.outer_loop;
    let cap = 4 * brep.half_edges.len();
    let first = ring(brep, lp, cap)?;
    let n = first.len();
    let is_drafted =
        |h: HalfEdgeHandle| across(brep, h).is_some_and(|s| s != face && drafted.contains_key(&s));
    let kinds: Vec<bool> = first.iter().map(|&h| is_drafted(h)).collect();
    let undrafted: Vec<HalfEdgeHandle> = (0..n).filter(|&k| !kinds[k]).map(|k| first[k]).collect();
    let isolated = (0..n).all(|k| kinds[k] || (kinds[(k + n - 1) % n] && kinds[(k + 1) % n]));
    if !isolated || undrafted.len() < 2 {
        return None;
    }
    let mut work = brep.clone().as_result();
    let mut apexes: HashSet<VertexHandle> = HashSet::default();
    for h in undrafted {
        apexes.insert(work.kve(h).ok()?.vertex);
    }
    // Apexes and corners alternate: every edge joins one of each.
    let contracted = ring(&work, lp, cap)?;
    let alternating = contracted.len() == 2 * apexes.len()
        && contracted.iter().all(|&h| {
            let next = work.half_edges.get(h).map(|e| e.next);
            let (a, b) = (origin(&work, h), next.and_then(|nx| origin(&work, nx)));
            matches!((a, b), (Some(a), Some(b)) if apexes.contains(&a) != apexes.contains(&b))
        });
    if !alternating || contracted.len() < 4 {
        return None;
    }
    loop {
        let p = ring(&work, lp, cap)?;
        let n = p.len();
        let k = (0..n).find(|&k| origin(&work, p[k]).is_some_and(|v| !apexes.contains(&v)))?;
        let (h_ax, h_xb) = (p[k], p[(k + 1) % n]);
        let c_a = origin(&work, h_ax)?;
        let x = origin(&work, h_xb)?;
        let c_b = origin(&work, p[(k + 2) % n])?;
        // The face merges into the side across `c_a x`; `x b` and the
        // rest of its loop now bound that side.
        work.kef(work.half_edges.get(h_ax)?.mate()?).ok()?;
        let side = work.half_edges.get(h_xb)?.loop_;
        let he_b = work.half_edges.get(h_xb)?.next;
        let he_a = leaving(&work, side, c_a, cap)?;
        let split = work.mef(he_b, he_a).ok()?;
        // The piece without `x` is the rest of the consumed loop.
        let holds_x = |b: &BRep, l: LoopHandle| {
            ring(b, l, cap).is_some_and(|r| r.iter().any(|&h| origin(b, h) == Some(x)))
        };
        let la = work.half_edges.get(split.half_edge)?.loop_;
        let lb = work.half_edges.get(split.half_edge_twin)?.loop_;
        let rest = if holds_x(&work, la) { lb } else { la };
        if n >= 5 {
            // `half_edge_twin` runs c_a → c_b: c_b merges into c_a.
            work.kve(split.half_edge_twin).ok()?;
            lp = rest;
            continue;
        }
        // Four edges: `rest` is the triangle c_b y c_a (the loop's own
        // sense); it merges into the side across `y c_a`, then the
        // corners merge.
        let tri = ring(&work, rest, cap)?;
        let h_ya = tri
            .into_iter()
            .find(|&h| origin(&work, h).is_some_and(|v| v != c_a && v != c_b))?;
        work.kef(work.half_edges.get(h_ya)?.mate()?).ok()?;
        work.kve(split.half_edge_twin).ok()?;
        work.nothing_left_of(brep.source(face));
        return Some(work);
    }
}
