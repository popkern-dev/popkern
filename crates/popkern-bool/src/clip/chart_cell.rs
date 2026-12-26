//! Chart-cell containment for faces on periodic surfaces (PK-304/305).
//!
//! A face of a periodic analytic surface occupies one CELL of the
//! (u, v) chart lattice; whether a curve span lies on the face is a
//! statement *modulo the lattice* in both axes. This module computes
//! the cell (continuous boundary ring + bounding box + periods) and
//! answers folded containment queries — replacing the ±π seam dance
//! and u-mean branch shifts for cell-resolvable faces. Design:
//! `docs/architecture/periodic-chart-cell-clipping.md`.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

/// One boundary pcurve's chained sample run.
pub(crate) struct RingRun {
    he: HalfEdgeHandle,
    t0: f64,
    t1: f64,
    samples: Vec<(f64, f64)>,
    /// The boundary pcurve the samples chord, for polishing a window
    /// end onto it (`chart_cell_crossings::polish_crossing`).
    pcurve: popkern_core::geometry::pcurve::Pcurve,
    /// Each chord's sag off the pcurve (`chart_cell_lens::chord_sags`).
    sags: Vec<f64>,
}

/// One face's chart cell: its continuous boundary ring in a single
/// branch, the ring's bounding box, and the surface periods.
pub(crate) struct ChartCell {
    /// Boundary sample runs, chained to continuity (one run per
    /// pcurve; consecutive runs meet end-to-start), each tagged with
    /// its half-edge and the pcurve parameter range.
    ring: Vec<RingRun>,
    /// The face's holes, each a ring chained as the outer one and moved
    /// onto the cell's branch (`chart_cell_ring`).
    holes: Vec<Vec<RingRun>>,
    /// Bounding box of the ring.
    pub u_range: (f64, f64),
    /// Bounding box of the ring (v).
    pub v_range: (f64, f64),
    u_period: Option<f64>,
    v_period: Option<f64>,
    /// The bounding-box reject's floor, 1e-9 in the chart's units at the
    /// tuned scale (`popkern_core::resolution::in_chart_units`).
    pad_floor: f64,
    /// True when the ring closes in the plane (no net period
    /// winding) — the precondition for even-odd containment.
    closes: bool,
    /// True when the ring runs counter-clockwise (positive area).
    counter_clockwise: bool,
    /// Coincidence band for boundary riding (the model's linear
    /// tolerance, read in uv): see `chart_cell_riding`.
    band: f64,
    /// The largest chord sag: how far the face reaches past the ring.
    max_sag: f64,
}

/// Compute the chart cell for `face`, or `None` when the face is not
/// cell-resolvable (aperiodic surface, no pcurves, or a ring that
/// winds the lattice — e.g. a full-period wall — which keeps the
/// existing tuned machinery).
pub(crate) fn face_chart_cell(
    brep: &BRep,
    face: FaceHandle,
    tolerance: &Tolerance,
) -> Option<ChartCell> {
    let sof = brep.faces.get(face)?.surface.as_ref()?;
    let (u_period, v_period) =
        popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(&sof.geometry);
    // DOUBLY-periodic surfaces only (torus): singly-periodic charts
    // (cylinder, sphere, cone) keep the long-tuned crossing machinery
    // — routing them through cells regressed the flush-gusset union's
    // watertight/volume oracle (measured 2026-08-21), while the
    // measured defect class the cell fixes (44% chart uncoverage,
    // double-claimed v-branch windows) is exclusive to two periodic
    // axes.
    if u_period.is_none() || v_period.is_none() {
        return None;
    }
    let periods = (u_period, v_period);
    let boundary = crate::clip::face_uv_boundary(brep, face)?;
    if boundary.is_empty() {
        return None;
    }
    let ring = chart_cell_ring::chain_runs(&boundary, periods, tolerance)?;
    // A winding ring (full-period wall) is not a planar polygon — not
    // cell-resolvable.
    if !chart_cell_ring::ring_closes(&ring, periods) {
        return None;
    }
    let ((u_lo, u_hi), (v_lo, v_hi)) = chart_cell_ring::ring_box(&ring);
    let area2 = chart_cell_ring::ring_area2(&ring);
    // Enclosed-area guard: a full primitive wall's boundary is its
    // seam (twice) plus degenerate pole rims — the chained "ring"
    // collapses to a zero-area line (measured: the sphere wall's cell
    // came out u[6.283, 6.283] and every record dropped Outside). A
    // cell must enclose real chart area; degenerate rings keep the
    // existing machinery, which understands full-chart walls.
    // The unit area of the chart at the tuned scale: a length parameter
    // (a plane's u and v, a cylinder's or cone's v) scales with the
    // resolution, so a small part's cell is not refused against an
    // absolute uv area (fixed-resolution.md S2).
    let tuned = popkern_core::tuned_scale();
    let (u_length, v_length) = sof.geometry.parameters_are_lengths();
    let unit_area = (if u_length { tuned } else { 1.0 }) * (if v_length { tuned } else { 1.0 });
    let min_area = 1.0e-6
        * u_period
            .or(v_period)
            .map(|p| p * p)
            .unwrap_or(unit_area)
            .max(((u_hi - u_lo) * (v_hi - v_lo)).abs());
    if area2.abs() * 0.5 < min_area.max(1.0e-9 * unit_area) {
        return None;
    }
    // Holes bound the face as its outer loop does (`chart_cell_ring`).
    // A hole that does not chain to a planar ring leaves the face to
    // the tuned machinery, as an outer ring would.
    let centre = (0.5 * (u_lo + u_hi), 0.5 * (v_lo + v_hi));
    let mut holes = Vec::new();
    for contour in crate::clip::face_uv_inner_boundaries(brep, face) {
        let mut hole = chart_cell_ring::chain_runs(&contour, periods, tolerance)?;
        if !chart_cell_ring::ring_closes(&hole, periods) {
            return None;
        }
        chart_cell_ring::move_onto_branch(&mut hole, centre, periods);
        holes.push(hole);
    }
    let max_sag = ring
        .iter()
        .chain(holes.iter().flatten())
        .flat_map(|r| r.sags.iter().copied())
        .fold(0.0, f64::max);
    Some(ChartCell {
        pad_floor: popkern_core::resolution::in_chart_units(1e-9 * tuned, &sof.geometry),
        ring,
        holes,
        u_range: (u_lo, u_hi),
        v_range: (v_lo, v_hi),
        u_period,
        v_period,
        closes: true,
        counter_clockwise: area2 > 0.0,
        band: tolerance.linear(),
        max_sag,
    })
}

impl ChartCell {
    /// Every boundary run: the outer ring's, then each hole's.
    pub(crate) fn runs(&self) -> impl Iterator<Item = &RingRun> {
        self.ring.iter().chain(self.holes.iter().flatten())
    }

    /// Fold a UV point into this cell's lattice branch (nearest
    /// whole-period image of each coordinate to the cell centre).
    pub(crate) fn fold(&self, u: f64, v: f64) -> (f64, f64) {
        let fold_axis = |x: f64, (lo, hi): (f64, f64), period: Option<f64>| match period {
            Some(p) if p.is_finite() && p > 0.0 => {
                let centre = 0.5 * (lo + hi);
                x - ((x - centre) / p).round() * p
            }
            _ => x,
        };
        (
            fold_axis(u, self.u_range, self.u_period),
            fold_axis(v, self.v_range, self.v_period),
        )
    }

    /// Folded containment: fold the point into the cell branch, then
    /// even-odd ray casting against the continuous ring, read against
    /// the pcurves themselves within a chord's sag (`chart_cell_lens`).
    pub(crate) fn contains(&self, u: f64, v: f64) -> bool {
        debug_assert!(self.closes);
        let (fu, fv) = self.fold(u, v);
        // Cheap bbox reject with a tolerance-free strict box (the
        // even-odd pass decides marginal points).
        let pad = self.pad_floor + self.max_sag;
        if fu < self.u_range.0 - pad
            || fu > self.u_range.1 + pad
            || fv < self.v_range.0 - pad
            || fv > self.v_range.1 + pad
        {
            return false;
        }
        // Even-odd over each ring's segments, the outer ring's and every
        // hole's (runs are continuous and consecutive runs meet, so
        // per-run windows cover a whole ring; each ring's head-tail
        // closure segment is added explicitly).
        let mut crossings = 0usize;
        let mut test_segment = |a: (f64, f64), b: (f64, f64)| {
            if (a.1 > fv) != (b.1 > fv) {
                let f = (fv - a.1) / (b.1 - a.1);
                let x = a.0 + f * (b.0 - a.0);
                if x > fu {
                    crossings += 1;
                }
            }
        };
        for ring in std::iter::once(&self.ring).chain(self.holes.iter()) {
            let mut prev: Option<(f64, f64)> = None;
            let mut first: Option<(f64, f64)> = None;
            for run in ring {
                for &p in &run.samples {
                    if let Some(q) = prev {
                        test_segment(q, p);
                    }
                    if first.is_none() {
                        first = Some(p);
                    }
                    prev = Some(p);
                }
            }
            if let (Some(last), Some(head)) = (prev, first) {
                test_segment(last, head);
            }
        }
        (crossings % 2 == 1) != self.lens_parity(fu, fv)
    }
}

/// Windows of `curve_uv`'s parameter range that lie inside the cell,
/// by dense sampling + bisection refinement at the in/out transitions.
/// A stretch riding the cell boundary takes one half-open verdict
/// (`chart_cell_riding`). Empty when the curve never enters the cell.
pub(crate) fn cell_windows(
    cell: &ChartCell,
    curve_uv: &popkern_core::geometry::nurbs_curve::NurbsCurve,
) -> Vec<(f64, f64)> {
    use popkern_core::geometry::curve::CurveEval as _;
    let (t0, t1) = curve_uv.parameter_range();
    let n = (curve_uv.control_points.len() * 4).clamp(96, 1024);
    let ts: Vec<f64> = (0..=n)
        .map(|i| t0 + (t1 - t0) * (i as f64) / (n as f64))
        .collect();
    let nudges = chart_cell_riding::riding_nudges(cell, curve_uv, &ts);
    let (ts, nudges) = chart_cell_between::with_hidden_crossings(cell, curve_uv, &ts, &nudges);
    let n = ts.len() - 1;
    let at = |t: f64, nudge: Option<(f64, f64)>| {
        let q = curve_uv.point_at(t);
        let (du, dv) = nudge.unwrap_or((0.0, 0.0));
        cell.contains(q.x + du, q.y + dv)
    };
    let refine = |mut lo: f64, mut hi: f64, lo_in: bool, nudge: Option<(f64, f64)>| -> f64 {
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if at(mid, nudge) == lo_in {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let mut windows: Vec<(f64, f64)> = Vec::new();
    let rounding = 64.0 * f64::EPSILON * t0.abs().max(t1.abs()).max(t1 - t0);
    let mut prev_in = at(ts[0], nudges[0]);
    let mut inside_since = prev_in.then_some(t0);
    for i in 1..=n {
        let now_in = at(ts[i], nudges[i]);
        if now_in != prev_in {
            // A transition at a riding stretch's end refines on the
            // stretch's own (nudged) verdict.
            let nudge = nudges[i - 1].or(nudges[i]);
            let mut cross = refine(ts[i - 1], ts[i], prev_in, nudge);
            if nudge.is_none() {
                // A chord's sag moves its crossing along a shallow
                // record by sag / sin(angle): sixteen sampling intervals
                // either side (a u-circle of radius 2200 chorded in 32
                // steps sags 10, and its crossing stood 1.4e-3 of the
                // record short of the pcurve's; scene 557).
                // Never past the transition before it, so windows keep
                // their order.
                let before = inside_since.or(windows.last().map(|w| w.1));
                let lo = before.map_or(ts[i.saturating_sub(17)], |b| {
                    ts[i.saturating_sub(17)].max(b)
                });
                let hi = ts[(i + 16).min(n)];
                cross = cell.polish_crossing(curve_uv, cross, (lo, hi));
            }
            if prev_in {
                // An entry and exit polished onto one root are a touch,
                // not a piece: the record meets the cell at a point (a
                // Villarceau circle at the torus's pinch, its window
                // 1.1e-15 long round 0.5), and a window within rounding
                // of no length is no span a curve can be split to
                // (FD3 S3). The floor is the parameter's representable
                // resolution, not a geometric tolerance.
                if let Some(start) = inside_since.take()
                    && cross - start > rounding
                {
                    windows.push((start, cross));
                }
            } else {
                inside_since = Some(cross);
            }
        }
        prev_in = now_in;
    }
    if let Some(start) = inside_since {
        windows.push((start, t1));
    }
    windows
}

/// The pair-clip entry: cell-fold windows for a cell-resolvable face,
/// `None` to keep the caller's tuned machinery. On a CLOSED record a
/// window through the record's parameter seam is ONE wrapped window
/// (exit beyond the range end, the joint clip's convention): the cell
/// of a face straddling the chart seam holds the arc of a u-circle
/// whose parameter starts at u = 0 as two windows, and the pieces met
/// at a junction no edge carries (measured, PK-942: a torus halved on
/// its equator under rotation_z(0.7) served 8 curveless edges there).
pub(crate) fn cell_clip(
    brep: &BRep,
    face: FaceHandle,
    uv: &popkern_core::geometry::nurbs_curve::NurbsCurve,
    is_closed: bool,
) -> Option<super::clip_uv::UvClipResult> {
    use popkern_core::geometry::curve::CurveEval as _;
    let cell = face_chart_cell(brep, face, &Tolerance::default())?;
    let mut windows = cell_windows(&cell, uv);
    let (t0, t1) = uv.parameter_range();
    if is_closed
        && windows.len() >= 2
        && let (Some(&(first_in, first_out)), Some(&(last_in, last_out))) =
            (windows.first(), windows.last())
        && first_in == t0
        && last_out == t1
    {
        windows.pop();
        windows[0] = (last_in, first_out + (t1 - t0));
    }
    if popkern_core::trace::trace_enabled("clip") {
        eprintln!(
            "  [cell-clip] {face:?} cell u[{:.3},{:.3}] v[{:.3},{:.3}] -> {} window(s)",
            cell.u_range.0,
            cell.u_range.1,
            cell.v_range.0,
            cell.v_range.1,
            windows.len()
        );
    }
    Some(if windows.is_empty() {
        super::clip_uv::UvClipResult::Outside
    } else {
        super::clip_uv::UvClipResult::Windows(windows)
    })
}

#[path = "chart_cell_crossings.rs"]
mod chart_cell_crossings;
pub(crate) use chart_cell_crossings::cell_crossings;

#[path = "chart_cell_between.rs"]
mod chart_cell_between;
#[path = "chart_cell_lens.rs"]
mod chart_cell_lens;
#[path = "chart_cell_riding.rs"]
mod chart_cell_riding;
#[path = "chart_cell_ring.rs"]
mod chart_cell_ring;

#[path = "chart_cell_dissolve.rs"]
mod chart_cell_dissolve;
pub(crate) use chart_cell_dissolve::edge_dissolve_keeps_cell_resolvable;

#[cfg(test)]
mod tests {
    use super::*;

    /// Ground-truth dump + coverage check of the primitive torus's
    /// face cells: every chart point must be covered by some
    /// cell-resolvable face (ignored dump helper).
    #[test]
    fn primitive_torus_cells_cover_the_chart() {
        let tol = Tolerance::default();
        let torus = popkern_core::topology::BRep::torus(1.0, 0.35).expect("torus");
        let mut cells = Vec::new();
        for (fh, _) in &torus.faces {
            match face_chart_cell(&torus, fh, &tol) {
                Some(c) => {
                    eprintln!(
                        "{fh:?}: u[{:.3},{:.3}] v[{:.3},{:.3}]",
                        c.u_range.0, c.u_range.1, c.v_range.0, c.v_range.1
                    );
                    cells.push((fh, c));
                }
                None => {
                    eprintln!("{fh:?}: NOT cell-resolvable");
                    if let Some(bnd) = crate::clip::face_uv_boundary(&torus, fh) {
                        for (he, pc) in &bnd {
                            let (t0, t1) = pc.parameter_range();
                            let p0 = pc.point_at(t0);
                            let p1 = pc.point_at(t1);
                            eprintln!(
                                "    he {he:?} ({:.4},{:.4})->({:.4},{:.4})",
                                p0.x, p0.y, p1.x, p1.y
                            );
                        }
                    }
                }
            }
        }
        // Chart coverage probe: every (u, v) grid point must be inside
        // at least one cell (fold-containment), else records there are
        // droppable by every face.
        let mut uncovered = 0;
        for i in 0..48 {
            for j in 0..48 {
                let u = (i as f64 + 0.5) / 48.0 * std::f64::consts::TAU;
                let v = (j as f64 + 0.5) / 48.0 * std::f64::consts::TAU;
                if !cells.iter().any(|(_, c)| c.contains(u, v)) {
                    uncovered += 1;
                    if uncovered <= 5 {
                        eprintln!("uncovered: u={u:.3} v={v:.3}");
                    }
                }
            }
        }
        assert_eq!(
            uncovered, 0,
            "{uncovered}/2304 chart points uncovered by face cells"
        );
    }
}
