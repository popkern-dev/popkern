//! Building a chart cell's rings: one boundary loop's pcurves chained to
//! continuity in the chart plane, for the outer loop and for each hole.
//!
//! A face's holes bound it as its outer loop does. A cell built from
//! the outer loop alone read a hole as face interior: on a torus face
//! capped by a plane in a hole, a record crossing the hole between two
//! points of its rim kept one window across it, and the walk met an
//! orbit of the record alone (scene 557). Each hole is chained like the
//! outer loop and moved by whole periods onto the cell's branch, so
//! even-odd containment over all the rings reads the face.

use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::HalfEdgeHandle;

use super::RingRun;

/// The fixed number of chords per boundary pcurve (each chord's sag is
/// read against the pcurve itself, `chart_cell_lens`).
const SAMPLES_PER_EDGE: usize = 32;

/// The chart periods of a doubly periodic cell.
pub(super) type Periods = (Option<f64>, Option<f64>);

/// Chain one loop's pcurves into continuous sample runs with EXACT
/// whole-period rebranching only: a seam edge's second use sits an
/// exact multiple of the period from the walk (shared pcurve), while
/// the arbitrary jumps at a cone apex or sphere pole are NOT exact
/// multiples — blind rounding folds such contours and mis-classifies
/// everything (the measured cone/sphere lesson in
/// `point_inside_face_uv`). `None` for a loop with a non-exact jump.
pub(super) fn chain_runs(
    contour: &[(HalfEdgeHandle, Pcurve)],
    (u_period, v_period): Periods,
    tolerance: &Tolerance,
) -> Option<Vec<RingRun>> {
    let exact_multiple = |delta: f64, period: Option<f64>| -> Option<f64> {
        match period {
            _ if delta.abs() < 1.0e-6 => Some(0.0),
            Some(p) if p.is_finite() && p > 0.0 => {
                let k = (delta / p).round();
                (k != 0.0 && (delta - k * p).abs() < 1.0e-6).then_some(k * p)
            }
            _ => None,
        }
    };
    let mut ring: Vec<RingRun> = Vec::new();
    let mut prev_end: Option<(f64, f64)> = None;
    for (he, pcurve) in contour {
        let (t0, t1) = pcurve.parameter_range();
        // A parameter range against the linear tolerance at the tuned
        // scale, a constant (fixed-resolution.md S2).
        if (t1 - t0).abs() < tolerance.linear() / popkern_core::tuned_scale() {
            continue;
        }
        let start = pcurve.point_at(t0);
        let (mut du, mut dv) = (0.0, 0.0);
        if let Some((pu, pv)) = prev_end {
            du = exact_multiple(pu - start.x, u_period)?;
            dv = exact_multiple(pv - start.y, v_period)?;
        }
        let mut run = Vec::with_capacity(SAMPLES_PER_EDGE + 1);
        let mut prev_sample: Option<(f64, f64)> = None;
        for i in 0..=SAMPLES_PER_EDGE {
            let t = t0 + (t1 - t0) * (i as f64) / (SAMPLES_PER_EDGE as f64);
            let q = pcurve.point_at(t);
            // Intra-run unwrap: a stored pcurve may itself cross the
            // seam mid-run (the primitive torus's seam-straddling
            // quadrant faces do), wrapping its samples by a whole
            // period. Nearest-branch each sample to its predecessor —
            // measured: without this, the seam-band quadrants' rings
            // spanned 3/4 of the WRONG side of the chart and 44% of
            // the torus chart was covered by NO face cell, dropping
            // every seam-hugging intersection arc.
            let unwrap = |x: f64, prev: f64, period: Option<f64>| match period {
                Some(p) if p.is_finite() && p > 0.0 => x - ((x - prev) / p).round() * p,
                _ => x,
            };
            let (mut x, mut y) = (q.x + du, q.y + dv);
            if let Some((px, py)) = prev_sample {
                x = unwrap(x, px, u_period);
                y = unwrap(y, py, v_period);
            }
            prev_sample = Some((x, y));
            run.push((x, y));
        }
        prev_end = run.last().copied();
        ring.push(RingRun {
            he: *he,
            t0,
            t1,
            sags: super::chart_cell_lens::chord_sags(&run, pcurve, t0, t1),
            samples: run,
            pcurve: pcurve.clone(),
        });
    }
    (!ring.is_empty()).then_some(ring)
}

/// The bounding box `((u_lo, u_hi), (v_lo, v_hi))` of a ring's samples.
pub(super) fn ring_box(ring: &[RingRun]) -> ((f64, f64), (f64, f64)) {
    let mut b = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    for &(x, y) in ring.iter().flat_map(|r| r.samples.iter()) {
        b = ((b.0.0.min(x), b.0.1.max(x)), (b.1.0.min(y), b.1.1.max(y)));
    }
    b
}

/// Whether a chained ring is a planar polygon: its tail meets its head
/// without a whole-period jump (net lattice winding zero), and it spans
/// less than a period in each periodic axis (a ring spanning (almost)
/// the full period is treated as winding: even-odd off the folded
/// query is then unreliable at the wrap).
pub(super) fn ring_closes(ring: &[RingRun], (u_period, v_period): Periods) -> bool {
    let (Some(head), Some(tail)) = (
        ring.first().and_then(|r| r.samples.first()),
        ring.last().and_then(|r| r.samples.last()),
    ) else {
        return false;
    };
    let ((u_lo, u_hi), (v_lo, v_hi)) = ring_box(ring);
    if !u_lo.is_finite() || !v_lo.is_finite() {
        return false;
    }
    let gap_gate = |period: Option<f64>, span: f64| {
        period
            .map(|p| p * 0.25)
            .unwrap_or(span.abs().max(1.0) * 0.5)
    };
    let winds = |period: Option<f64>, lo: f64, hi: f64| {
        period.map(|p| hi - lo >= p * 0.999).unwrap_or(false)
    };
    (head.0 - tail.0).abs() < gap_gate(u_period, u_hi - u_lo)
        && (head.1 - tail.1).abs() < gap_gate(v_period, v_hi - v_lo)
        && !winds(u_period, u_lo, u_hi)
        && !winds(v_period, v_lo, v_hi)
}

/// Twice the signed area a ring encloses (positive counter-clockwise).
pub(super) fn ring_area2(ring: &[RingRun]) -> f64 {
    let mut area2 = 0.0;
    let mut prev: Option<(f64, f64)> = None;
    let mut first: Option<(f64, f64)> = None;
    for &p in ring.iter().flat_map(|r| r.samples.iter()) {
        if let Some(q) = prev {
            area2 += q.0 * p.1 - p.0 * q.1;
        }
        if first.is_none() {
            first = Some(p);
        }
        prev = Some(p);
    }
    if let (Some(last), Some(head)) = (prev, first) {
        area2 += last.0 * head.1 - head.0 * last.1;
    }
    area2
}

/// Move a hole's ring by whole periods so its box centre lies nearest
/// the cell's centre: the hole's branch in the cell.
pub(super) fn move_onto_branch(hole: &mut [RingRun], centre: (f64, f64), periods: Periods) {
    let ((u_lo, u_hi), (v_lo, v_hi)) = ring_box(hole);
    let shift = |mid: f64, c: f64, period: Option<f64>| match period {
        Some(p) if p.is_finite() && p > 0.0 => -((mid - c) / p).round() * p,
        _ => 0.0,
    };
    let du = shift(0.5 * (u_lo + u_hi), centre.0, periods.0);
    let dv = shift(0.5 * (v_lo + v_hi), centre.1, periods.1);
    if du == 0.0 && dv == 0.0 {
        return;
    }
    for p in hole.iter_mut().flat_map(|r| r.samples.iter_mut()) {
        *p = (p.0 + du, p.1 + dv);
    }
}
