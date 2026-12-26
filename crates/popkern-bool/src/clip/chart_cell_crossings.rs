//! Split-stage cell crossings for doubly-periodic faces (extracted
//! from `chart_cell.rs` under the file-size ratchet): boundary-run
//! attribution (`nearest_boundary`) and the dense-sample + bisection
//! crossing scan (`cell_crossings`).

use popkern_core::geometry::PortableMath;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use super::{ChartCell, cell_windows, face_chart_cell};

impl ChartCell {
    /// Locate the boundary half-edge nearest a folded UV point, with
    /// the boundary parameter at the closest approach. Used to
    /// attribute a window end (an in/out transition of the query) to
    /// the boundary edge it crosses, for the split stage's
    /// vertex-creation machinery.
    pub(crate) fn nearest_boundary(&self, fu: f64, fv: f64) -> Option<(HalfEdgeHandle, f64, f64)> {
        let (run, i, s, d) = self.nearest_chord(fu, fv)?;
        let frac = (i as f64 + s) / (run.samples.len().saturating_sub(1).max(1)) as f64;
        Some((run.he, run.t0 + (run.t1 - run.t0) * frac, d))
    }

    /// A window end found against the ring's chords, moved onto the
    /// boundary pcurve itself: the ring samples each pcurve at a fixed
    /// count, so on a large face a chord stands off its pcurve far past
    /// the linear tolerance (a 730-long torus edge chorded in 32 steps
    /// sags 0.04 in space, and a record's piece kept that overshoot past
    /// the edge's vertex, its end dangling; scene 546). Newton on
    /// `curve_uv(t) + fold = pcurve(b) + shift`, from the chord crossing
    /// and its nearest sample run, `shift` the run's chain and unwrap
    /// offset there. The polished end is kept only when it converges
    /// inside `bracket` (the sampling intervals around the chord
    /// crossing) with the boundary parameter on the chords beside the
    /// nearest; otherwise, as at a tangent graze, the chord crossing
    /// stands.
    pub(crate) fn polish_crossing(
        &self,
        curve_uv: &popkern_core::geometry::nurbs_curve::NurbsCurve,
        t: f64,
        bracket: (f64, f64),
    ) -> f64 {
        use popkern_core::geometry::curve::CurveEval as _;
        let q = curve_uv.point_at(t);
        let (fu, fv) = self.fold(q.x, q.y);
        let fold = (fu - q.x, fv - q.y);
        let Some((run, seg, s, _)) = self.nearest_chord(fu, fv) else {
            return t;
        };
        let n = run.samples.len().saturating_sub(1).max(1) as f64;
        let param = |k: f64| run.t0 + (run.t1 - run.t0) * k / n;
        let mut b = param(seg as f64 + s);
        let anchor = param(seg as f64);
        let at_anchor = run.pcurve.point_at(anchor);
        let shift = (
            run.samples[seg].0 - at_anchor.x,
            run.samples[seg].1 - at_anchor.y,
        );
        // The root sought is the pcurve's own crossing under this chord:
        // the boundary parameter stays within the chords beside it.
        let near = (param(seg as f64 - 1.0), param(seg as f64 + 2.0));
        let (b_lo, b_hi) = (
            near.0.min(near.1).max(run.t0.min(run.t1)),
            near.0.max(near.1).min(run.t0.max(run.t1)),
        );
        let mut tt = t;
        for _ in 0..24 {
            let c = curve_uv.point_at(tt);
            let p = run.pcurve.point_at(b);
            let r = (c.x + fold.0 - p.x - shift.0, c.y + fold.1 - p.y - shift.1);
            if r.0.phypot(r.1) <= 1.0e-13 {
                break;
            }
            let dc = curve_uv.derivative_at(tt, 1);
            let dp = run.pcurve.tangent_at(b);
            // J = [dc, -dp]; solve J (dt, db) = -r.
            let det = dc.x * -dp.y - (-dp.x) * dc.y;
            let scale = dc.x.phypot(dc.y) * dp.x.phypot(dp.y);
            if !det.is_finite() || det.abs() <= 1.0e-8 * scale {
                return t;
            }
            let dt = (-r.0 * -dp.y - (-dp.x) * -r.1) / det;
            let db = (dc.x * -r.1 - -r.0 * dc.y) / det;
            tt += dt;
            b += db;
            if !(bracket.0..=bracket.1).contains(&tt) || !(b_lo..=b_hi).contains(&b) {
                return t;
            }
        }
        let c = curve_uv.point_at(tt);
        let p = run.pcurve.point_at(b);
        let residual = (c.x + fold.0 - p.x - shift.0).phypot(c.y + fold.1 - p.y - shift.1);
        if residual <= 1.0e-10 { tt } else { t }
    }

    /// The ring run and chord nearest a folded uv point, with the
    /// chord fraction and distance at the closest approach.
    fn nearest_chord(&self, fu: f64, fv: f64) -> Option<(&super::RingRun, usize, f64, f64)> {
        let mut best: Option<(&super::RingRun, usize, f64, f64)> = None;
        for run in self.runs() {
            for (i, w) in run.samples.windows(2).enumerate() {
                let (a, b) = (w[0], w[1]);
                let (dx, dy) = (b.0 - a.0, b.1 - a.1);
                let l2 = dx * dx + dy * dy;
                let s = if l2 < 1e-30 {
                    0.0
                } else {
                    (((fu - a.0) * dx + (fv - a.1) * dy) / l2).clamp(0.0, 1.0)
                };
                let (px, py) = (a.0 + s * dx, a.1 + s * dy);
                let d2 = (fu - px) * (fu - px) + (fv - py) * (fv - py);
                if best.as_ref().is_none_or(|(_, _, _, bd)| d2 < *bd) {
                    best = Some((run, i, s, d2));
                }
            }
        }
        best.map(|(run, i, s, d2)| (run, i, s, d2.sqrt()))
    }
}

/// Cell-based boundary crossings for the SPLIT stage: window ends of
/// the folded query, each attributed to the boundary half-edge it
/// crosses (PK-304 — the earlier crossing search silently missed
/// splits on negative-branch and seam-band cells, leaving disc
/// regions connected and classification flood-fill leaking through).
/// `None` when the face is not cell-resolvable.
pub(crate) fn cell_crossings(
    brep: &BRep,
    face: FaceHandle,
    curve_uv: &popkern_core::geometry::nurbs_curve::NurbsCurve,
    tolerance: &Tolerance,
) -> Option<Vec<crate::clip::clip_uv::UvCrossing>> {
    use popkern_core::geometry::curve::CurveEval as _;
    let cell = face_chart_cell(brep, face, tolerance)?;
    let (t0, t1) = curve_uv.parameter_range();
    let windows = cell_windows(&cell, curve_uv);
    let mut crossings = Vec::new();
    let _ = (t0, t1);
    for (enter, exit) in windows {
        for t_cross in [enter, exit] {
            // Window ends at the CURVE ends are kept when they sit on
            // the boundary: pair-level clipping already trims records
            // to in-face spans, so a clipped record's endpoints ARE
            // boundary crossings — the split stage needs them to
            // create junction vertices (skipping them re-broke every
            // split: 0 crossings, midpoint-inside, no partition).
            // Interior truncations are rejected by the
            // boundary-distance gate below either way.
            let q = curve_uv.point_at(t_cross);
            let (fu, fv) = cell.fold(q.x, q.y);
            let (he, t_boundary, dist) = cell.nearest_boundary(fu, fv)?;
            // The transition must actually sit on the boundary — a
            // fold artifact far from the ring is not a crossing.
            let scale = (cell.u_range.1 - cell.u_range.0)
                .abs()
                .max((cell.v_range.1 - cell.v_range.0).abs());
            if dist > scale * 1.0e-2 {
                continue;
            }
            crossings.push(crate::clip::clip_uv::UvCrossing {
                t_curve: t_cross,
                boundary_he: he,
                t_boundary,
            });
        }
    }
    Some(crossings)
}

#[cfg(test)]
#[path = "chart_cell_crossings_tests.rs"]
pub(super) mod tests;
