//! Global self-intersection trim for a single body (PK-327, design §5
//! Stage 4).
//!
//! Consumes a [`SelfIntersectionScan`]: splits both faces of every
//! detected pair along the shared curve (`Split::along`),
//! classifies every face of the split body with the caller's `keep`
//! predicate, removes the rejected region
//! ([`BRep::remove_face_region_to_boundary`]), and re-closes the rim
//! by welding the opposing boundary copies of each intersection curve
//! ([`BRep::weld_boundary_edge_pair`]).
//!
//! The split body stays CONNECTED through all of this — the E3 probe
//! outcome (recorded in the design doc): the graph-walk/assemble arm
//! of the cascade is not needed for self-trims, because splitting one
//! body along its own intersection curves never separates it; only
//! the splitter is shared with the boolean pipeline.

use std::collections::BTreeSet;

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle};

use crate::error::BoolError;
use crate::ops::self_intersect::SelfIntersectionScan;
use crate::split::{Cut, Split};

/// Result of [`trim_self_intersections`].
#[derive(Debug)]
pub struct SelfTrimOutcome {
    /// The trimmed, re-closed body.
    pub body: BRep,
    /// Faces removed as unrealized (post-split count).
    pub removed_faces: usize,
    /// Boundary-edge pairs welded along intersection curves.
    pub welded_seams: usize,
}

/// Trim `body` along the scan's curves, keeping exactly the faces the
/// `keep` predicate accepts, and re-close the rim.
///
/// `keep` is consulted once per face of the SPLIT body (fragments
/// included) together with the pre-split face it descends from
/// (identity for unsplit faces); it owns the realization semantics
/// (for offset skins: does any sample of the face achieve its own
/// offset distance against the source body?).
///
/// # Errors
///
/// [`BoolError::SelfTrimFailed`] when the predicate rejects everything
/// (empty result), the region removal fails, or the rim does not close
/// into opposing weld pairs. [`BoolError::SplitFailed`]-class
/// diagnostics propagate from the splitter. The input body is never
/// mutated — the outcome carries the new body.
pub fn trim_self_intersections(
    body: &BRep,
    scan: &SelfIntersectionScan,
    keep: &dyn Fn(&BRep, FaceHandle, FaceHandle) -> bool,
) -> Result<SelfTrimOutcome, BoolError> {
    let tolerance = &popkern_core::tolerance::Tolerance::default();
    let cuts: Vec<Cut<'_>> = scan
        .curves
        .iter()
        .map(|c| Cut {
            faces: vec![c.face_a, c.face_b],
            curve: &c.curve,
        })
        .collect();

    let pre_boundary: BTreeSet<EdgeHandle> = body.free_edges().into_iter().collect();
    let split = Split::along(body.clone().as_result(), &cuts)?;

    let trace = popkern_core::trace::trace_enabled("trim");
    let dead: BTreeSet<FaceHandle> = split
        .body
        .faces
        .keys()
        .filter(|&fh| {
            let origin = split.origin(fh);
            let alive = keep(&split.body, fh, origin);
            if trace {
                let n = split.body.face_outer_loop_positions(fh).len();
                let c = centroid(&split.body, fh);
                eprintln!(
                    "  [trim] face {fh:?} (origin {origin:?}, {n} verts, centroid {c:?}): {}",
                    if alive { "ALIVE" } else { "dead" }
                );
            }
            !alive
        })
        .collect();
    let mut split_body = split.body;
    if dead.is_empty() {
        return Ok(SelfTrimOutcome {
            body: split_body,
            removed_faces: 0,
            welded_seams: 0,
        });
    }
    if dead.len() >= split_body.faces.len() {
        return Err(BoolError::SelfTrimFailed(
            "the whole body is unrealized — nothing would survive the trim".into(),
        ));
    }

    let removed_faces = dead.len();
    split_body
        .remove_face_region_to_boundary(&dead)
        .map_err(|e| BoolError::SelfTrimFailed(format!("region removal failed: {e}")))?;

    // Re-close: the new boundary edges are the opposing copies of the
    // intersection curves (one per split side). Pair by opposed
    // endpoints + agreeing midpoints, then weld.
    let new_boundary: Vec<EdgeHandle> = split_body
        .free_edges()
        .into_iter()
        .filter(|eh| !pre_boundary.contains(eh))
        .collect();
    // Both copies of a curve carry it: ends and middle say which they are.
    let signature = |brep: &BRep, eh: EdgeHandle| -> Option<(Point3, Point3, Point3)> {
        let fin = brep.half_edges.get(brep.edges[eh].half_edge)?;
        let curve = brep.edges[eh].curve.as_ref()?;
        let start = brep.vertices[fin.origin].position;
        let end = brep.vertices[brep.half_edges[fin.next].origin].position;
        let mid = curve.geometry.point_at((curve.t_start + curve.t_end) * 0.5);
        Some((start, end, mid))
    };
    let tol = tolerance.linear() * 10.0;
    let mut welded_seams = 0usize;
    let mut unpaired: Vec<EdgeHandle> = new_boundary;
    if trace {
        for &eh in &unpaired {
            if let Some((s0, s1, sm)) = signature(&split_body, eh) {
                eprintln!("  [trim] rim {eh:?}: start {s0:?} end {s1:?} mid {sm:?}");
            }
        }
    }
    while let Some(keep_edge) = unpaired.pop() {
        if !split_body.is_free_edge(keep_edge) {
            continue; // already welded as a partner
        }
        let Some((k0, k1, km)) = signature(&split_body, keep_edge) else {
            return Err(BoolError::SelfTrimFailed(format!(
                "rim edge {keep_edge:?} has no surviving half-edge"
            )));
        };
        let partner = unpaired
            .iter()
            .copied()
            .filter(|eh| split_body.is_free_edge(*eh))
            .find(|&eh| {
                signature(&split_body, eh).is_some_and(|(x0, x1, xm)| {
                    (x0 - k1).length() <= tol
                        && (x1 - k0).length() <= tol
                        && (xm - km).length() <= tol
                })
            });
        let Some(kill_edge) = partner else {
            return Err(BoolError::SelfTrimFailed(format!(
                "rim edge {keep_edge:?} has no opposing weld partner — the trim region \
                 does not close (start {k0:?}, end {k1:?})"
            )));
        };
        if trace {
            eprintln!("  [trim] weld {keep_edge:?} <- {kill_edge:?}");
        }
        split_body
            .weld_boundary_edge_pair(keep_edge, kill_edge, tolerance)
            .map_err(|e| BoolError::SelfTrimFailed(format!("seam weld failed: {e}")))?;
        welded_seams += 1;
    }

    // Orphan sweep: welding can strand anchor vertices whose every
    // half-edge was redirected (trace identifies producers).
    let orphaned = split_body.drop_loose_vertices();
    if trace && orphaned > 0 {
        eprintln!("  [trim] {orphaned} orphan vertex(es) dropped");
    }

    if trace {
        // Connected components over twin-face adjacency.
        let mut comp: std::collections::BTreeMap<FaceHandle, usize> = Default::default();
        let mut next = 0usize;
        for fh in split_body.faces.keys() {
            if comp.contains_key(&fh) {
                continue;
            }
            let mut stack = vec![fh];
            while let Some(f) = stack.pop() {
                if comp.insert(f, next).is_some() {
                    continue;
                }
                let face = &split_body.faces[f];
                for lh in std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied()) {
                    let Some(l) = split_body.loops.get(lh) else {
                        continue;
                    };
                    let start = l.half_edge;
                    let mut cur = start;
                    for _ in 0..=split_body.half_edges.len() {
                        let Some(he) = split_body.half_edges.get(cur) else {
                            break;
                        };
                        if let Some(tw) = he.mate().and_then(|m| split_body.half_edges.get(m))
                            && let Some(tl) = split_body.loops.get(tw.loop_)
                            && !comp.contains_key(&tl.face)
                        {
                            stack.push(tl.face);
                        }
                        cur = he.next;
                        if cur == start {
                            break;
                        }
                    }
                }
            }
            next += 1;
        }
        eprintln!("  [trim] {} connected component(s) after welds", next);
    }

    // Batch postconditions: the whole welded body validates (welds
    // check only local consistency — intermediate slit states are
    // legal mid-batch), and the boundary set is exactly what the
    // caller started with (open-sheet rims survive; nothing leaks).
    split_body.validate().map_err(|e| {
        BoolError::SelfTrimFailed(format!(
            "welded body failed validation: {e} (V={} E={} F={} L={} HE={} shells={} boundary={})",
            split_body.vertices.len(),
            split_body.edges.len(),
            split_body.faces.len(),
            split_body.loops.len(),
            split_body.half_edges.len(),
            split_body.back_shell_count(),
            split_body.free_edges().len(),
        ))
    })?;
    if split_body.free_edges().into_iter().collect::<BTreeSet<_>>() != pre_boundary {
        return Err(BoolError::SelfTrimFailed(format!(
            "trim changed the boundary set: {} before, {} after",
            pre_boundary.len(),
            split_body.free_edges().len()
        )));
    }

    Ok(SelfTrimOutcome {
        body: split_body,
        removed_faces,
        welded_seams,
    })
}

/// Face centroid of outer-loop vertex positions (trace only).
fn centroid(brep: &BRep, fh: FaceHandle) -> Point3 {
    let ps = brep.face_outer_loop_positions(fh);
    let n = ps.len().max(1) as f64;
    let mut c = Point3::new(0.0, 0.0, 0.0);
    for p in &ps {
        c.x += p.x / n;
        c.y += p.y / n;
        c.z += p.z / n;
    }
    c
}
