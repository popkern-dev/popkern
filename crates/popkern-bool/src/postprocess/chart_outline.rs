//! The loop that outlines a whole closed surface: its seams, out and back,
//! their copies a period apart. It looks like a slit (every fin's mate is in
//! the same loop) and is a boundary, the outer one of any face it is on.

use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle, LoopHandle};

/// `loop_`'s fins from its first round to it, `None` where the ring is broken.
fn fins(brep: &BRep, loop_: LoopHandle) -> Option<Vec<HalfEdgeHandle>> {
    let start = brep.loops.get(loop_)?.half_edge;
    let mut out = Vec::new();
    let mut cursor = start;
    for _ in 0..=brep.half_edges.len() {
        out.push(cursor);
        cursor = brep.half_edges.get(cursor)?.next;
        if cursor == start {
            return Some(out);
        }
    }
    None
}

/// Whether `loop_` of `face`, a pure slit, is the outline of its whole
/// closed surface: its seams' copies a period apart, enclosing the chart. A
/// weave run out and back on one line encloses none of it. A ball cut in two
/// by faces of the other bodies, its cap put back into its hole, is bounded
/// by its seam alone; retired as a weave it lost (A ∪ B) − C the void C
/// leaves (corpus SL-X3 665).
pub(super) fn bounds_whole_chart(brep: &BRep, face: FaceHandle, loop_: LoopHandle) -> bool {
    let Some(surface) = brep.faces.get(face).and_then(|f| f.surface.as_ref()) else {
        return false;
    };
    let ((u0, u1), (v0, v1)) = surface.geometry.parameter_range();
    let chart = (u1 - u0) * (v1 - v0);
    let mut enclosed = 0.0;
    for h in fins(brep, loop_).unwrap_or_default() {
        let Some(pcurve) = brep.half_edges.get(h).and_then(|h| h.pcurve.as_ref()) else {
            return false;
        };
        let (t0, t1) = pcurve.parameter_range();
        let at = |k: usize| pcurve.point_at(t0 + (t1 - t0) * k as f64 / 8.0);
        for k in 0..8 {
            let (p, q) = (at(k), at(k + 1));
            enclosed += 0.5 * (p.x + q.x) * (q.y - p.y);
        }
    }
    chart.is_finite() && 2.0 * enclosed.abs() > chart
}

/// Make the loop outlining `face`'s whole surface its outer one, where it
/// was left among the holes. Merging a ball's cap with the rest of the ball
/// kept the cap's ring as the outer loop and the ball's seam as a hole: the
/// seam was then swept away as a slit, the ring read as bounding the cap,
/// and (A ∪ B) − C came out with C's cap for its hollow (corpus SG-X3 4089).
pub(super) fn outline_as_outer(brep: &mut BRep, face: FaceHandle) {
    let Some(data) = brep.faces.get(face) else {
        return;
    };
    let ring = data.outer_loop;
    if bounds_whole_chart(brep, face, ring) {
        return;
    }
    let Some(outline) = data.inner_loops.iter().copied().find(|&l| {
        let slit = fins(brep, l).is_some_and(|fins| {
            fins.iter().all(|&h| {
                let mate = brep.half_edges[h].mate();
                mate.is_some_and(|m| m != h && fins.contains(&m))
            })
        });
        slit && bounds_whole_chart(brep, face, l)
    }) else {
        return;
    };
    brep.retain_face_inner_loops(face, |&l| l != outline);
    brep.set_face_outer_loop(face, outline);
    brep.add_face_inner_loop(face, ring);
}

#[cfg(test)]
#[path = "chart_outline_tests.rs"]
mod tests;
