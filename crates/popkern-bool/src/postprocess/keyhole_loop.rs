//! Pinched keyhole loop normalization (PK-468).
//!
//! A face whose inner loop SHARES A VERTEX with its outer loop is a
//! keyhole the fragment walk left split: at the pinch vertex the walk
//! closed the outer cycle straight through (`in → out`) and emitted
//! the remaining boundary — typically a load-bearing seam slit plus
//! the ring it charts — as a separate inner loop touching the outer
//! loop at that vertex. The canonical form threads ONE boundary cycle
//! through the pinch (measured: the M4 socket-cap tip-chamfer cone
//! serves with its seam slit and tip rim inside the outer loop, while
//! the M5 countersunk tip cone carried the identical geometry as the
//! split form — the mesher's period-window fold then collapsed the
//! slit into a zero-width spur, the face declined to a fallback that
//! produced no triangles, and every neighbour tore along the shared
//! boundary: 159 open mesh edges).
//!
//! The merge is a pure half-edge splice at the shared vertex — no
//! vertex, edge, or face changes, loop count −1 — and is transactional:
//! the merged loop must be one cycle carrying every member of both
//! originals, and structural validation must not regress, else the
//! face keeps its split form. Geometry (curves, pcurves, positions) is
//! untouched, so semantic ownership and stable names are preserved by
//! construction.

use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle, LoopHandle, VertexHandle};

/// Report from the pinched-keyhole merge pass.
#[derive(Debug, Clone, Copy, Default)]
pub struct KeyholeLoopReport {
    /// Inner loops spliced into their face's outer loop.
    pub merged: usize,
    /// Candidates declined (cycle or validation regressed) and rolled
    /// back.
    pub declined: usize,
}

/// Merge inner loops that share a vertex with their face's outer loop.
///
/// Iterates to a fixed point: each merge removes one inner loop, and a
/// face may carry several pinches.
pub fn merge_pinched_keyhole_loops(brep: &mut BRep) -> KeyholeLoopReport {
    merge_pinched_keyhole_loops_in(brep, &crate::serve_region::ServeRegion::Whole)
}

/// [`merge_pinched_keyhole_loops`] on the faces `region` admits (a
/// splice edits one face and creates none).
pub(crate) fn merge_pinched_keyhole_loops_in(
    brep: &mut BRep,
    region: &crate::serve_region::ServeRegion,
) -> KeyholeLoopReport {
    let mut report = KeyholeLoopReport::default();
    let mut settled = Vec::new();
    while let Some((face, inner, vertex)) = find_pinched_pair(brep, region, &settled) {
        if splice_at_pinch(brep, face, inner, vertex) {
            report.merged += 1;
            // The splice pairs the face's corners at the first shared
            // vertex blind; where the loops shared another, the merged
            // loop passes it twice and may cross there (scene 222: a
            // lens touching the outer loop at both ends). Swapped back,
            // its corners part the loop again at that vertex as the
            // wedges hold it, into the boundaries of two discs touching
            // at both: each becomes a face. Both are settled, as
            // splicing again would undo the swap (the pin spun between
            // the two forms).
            if brep.repair_pinch_corners_on(face) > 0 {
                settled.push(face);
                let inner = brep.faces.get(face).map(|f| f.inner_loops.clone());
                for l in inner.unwrap_or_default() {
                    if let Ok(parted) = brep.part_face_at_loop(face, l) {
                        settled.push(parted);
                    }
                }
            }
        } else {
            report.declined += 1;
            break;
        }
    }
    report
}

/// Find one face, an inner loop of it and a vertex both that loop and the
/// outer one pass. Handle identity,
/// not position: a positional match between distinct vertices is a
/// different class (the near-tangent weld family), never a keyhole.
/// Faces in `settled` had their corners swapped back after a splice and
/// keep the loops the swap left.
fn find_pinched_pair(
    brep: &BRep,
    region: &crate::serve_region::ServeRegion,
    settled: &[FaceHandle],
) -> Option<(FaceHandle, LoopHandle, VertexHandle)> {
    for (fh, face) in brep.faces.iter() {
        if face.inner_loops.is_empty() || !region.admits_face(fh) || settled.contains(&fh) {
            continue;
        }
        let outer_members = loop_members(brep, face.outer_loop)?;
        // A pinch between two loops of carried edges only is `a`'s.
        let outer_touched = region.admits_loop(face.outer_loop);
        for &inner in &face.inner_loops {
            if !outer_touched && !region.admits_loop(inner) {
                continue;
            }
            let inner_members = loop_members(brep, inner)?;
            for &hi in &inner_members {
                let vi = brep.half_edges.get(hi)?.origin;
                for &ho in &outer_members {
                    if brep.half_edges.get(ho)?.origin == vi {
                        return Some((fh, inner, vi));
                    }
                }
            }
        }
    }
    None
}

/// Collect a loop's half-edges by walking `next` from its anchor.
/// `None` when the cycle is broken (defensive: a broken loop is louder
/// upstream residue this pass must not touch).
fn loop_members(brep: &BRep, lh: LoopHandle) -> Option<Vec<HalfEdgeHandle>> {
    let start = brep.loops.get(lh)?.half_edge;
    let mut members = Vec::new();
    let mut cursor = start;
    for _ in 0..brep.half_edges.len() + 1 {
        members.push(cursor);
        cursor = brep.half_edges.get(cursor)?.next;
        if cursor == start {
            return Some(members);
        }
    }
    None
}

/// Join `inner` to the face's outer loop at `vertex`, which both pass
/// (`BRep::join_loops_at_vertex`); taken back where validation regresses.
fn splice_at_pinch(
    brep: &mut BRep,
    face: FaceHandle,
    inner: LoopHandle,
    vertex: VertexHandle,
) -> bool {
    let snapshot = brep.clone();
    let Some(outer) = brep.faces.get(face).map(|f| f.outer_loop) else {
        return false;
    };
    let before = brep.validate_collect_structural().len();
    let joined = brep.join_loops_at_vertex(face, outer, inner, vertex);
    if joined.is_err() || brep.validate_collect_structural().len() > before {
        *brep = snapshot;
        return false;
    }
    if popkern_core::trace::trace_enabled("boolean") {
        eprintln!("  [keyhole] face {face:?}: inner loop {inner:?} joined to the outer at a pinch");
    }
    true
}

#[cfg(test)]
#[path = "keyhole_loop_tests.rs"]
mod tests;
