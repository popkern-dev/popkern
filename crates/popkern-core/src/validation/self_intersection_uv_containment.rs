//! UV trim-polygon containment for the self-intersection validator:
//! period-branch unwrapping, polygon assembly helpers, and the
//! point-in-loop classification (periodic-aware).
//!
//! Split out of `self_intersection_trim.rs` to keep it under the
//! 500-line structural cap.

use crate::geometry::chart::leaps::LEAP;
use popkern_math::PortableMath;

use crate::geometry::chart::{Axis, ChartDescriptor};
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// The periods of a chart along u and v, `None` where it is open. A closed
/// NURBS chart has its knot span's: read as open, a ball's loop crossing
/// the closure tore, and a lobe through its pole read inside out (BB-V
/// 15059, PK-1428).
pub(in crate::validation) type Periods = (Option<f64>, Option<f64>);

/// The periods `surface`'s chart closes with, a closed NURBS's knot span
/// among them.
pub(in crate::validation) fn chart_periods(surface: &SurfaceGeometry) -> Periods {
    let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
    let period = |axis| descriptor.period(axis).map(|p| p.period);
    (period(Axis::U), period(Axis::V))
}

#[derive(Debug, Clone, Copy)]
pub(in crate::validation) struct UvPoint {
    pub(in crate::validation) u: f64,
    pub(in crate::validation) v: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::validation) enum TrimContainment {
    Outside,
    Boundary,
    Interior,
}

pub(super) fn unwrap_uv_for_query(uv: UvPoint, query: UvPoint, periods: Periods) -> UvPoint {
    let nearest = |mut x: f64, to: f64, period: Option<f64>| {
        if let Some(p) = period {
            while x - to > p * 0.5 {
                x -= p;
            }
            while to - x > p * 0.5 {
                x += p;
            }
        }
        x
    };
    UvPoint {
        u: nearest(uv.u, query.u, periods.0),
        v: nearest(uv.v, query.v, periods.1),
    }
}

pub(super) fn push_distinct_uv(polygon: &mut Vec<UvPoint>, uv: UvPoint) {
    let duplicate = polygon
        .last()
        .is_some_and(|last| (last.u - uv.u).phypot(last.v - uv.v) < 1.0e-12);
    if !duplicate {
        polygon.push(uv);
    }
}

/// Periodic-aware containment: a point on a periodic surface is
/// covered by the trim if ANY period image of it lies inside the
/// chain-unwrapped loop polygon. The polygon is branch-coherent per
/// axis (see `loop_uv_polygon`), so testing the query shifted by the
/// whole periods that land inside the polygon's extent is exact.
/// Both axes are handled — a torus is periodic in u AND v, and
/// u-only image search left v-seam-crossing loops classified against
/// a torn polygon (measured: rotated torus×torus union, phantom
/// SelfIntersection between an A-face and a B-face 0.267 from the
/// B-face's true boundary; 18.75% of the B-chart read as
/// double-covered under a 48×48 sweep).
pub(in crate::validation) fn point_in_uv_loop_periodic(
    point: UvPoint,
    loop_polygon: &[UvPoint],
    tolerance: f64,
    periods: Periods,
) -> TrimContainment {
    // The coordinate at each period image the polygon's extent reaches.
    let images = |period: Option<f64>, coord: f64, extent: Option<(f64, f64)>| -> Vec<f64> {
        match (period, extent) {
            (Some(p), Some((lo, hi))) => {
                let first = ((lo - tolerance - coord) / p).floor() as i64;
                let last = ((hi + tolerance - coord) / p).ceil() as i64;
                (first..=last).map(|k| coord + k as f64 * p).collect()
            }
            _ => vec![coord],
        }
    };
    let extent = |pick: fn(&UvPoint) -> f64| -> Option<(f64, f64)> {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in loop_polygon {
            lo = lo.min(pick(p));
            hi = hi.max(pick(p));
        }
        (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
    };
    let us = images(periods.0, point.u, extent(|p| p.u));
    let vs = images(periods.1, point.v, extent(|p| p.v));
    let mut strongest = TrimContainment::Outside;
    for &u in &us {
        for &v in &vs {
            let shifted = UvPoint { u, v };
            match point_in_uv_loop(shifted, loop_polygon, tolerance) {
                TrimContainment::Interior => return TrimContainment::Interior,
                TrimContainment::Boundary => strongest = TrimContainment::Boundary,
                TrimContainment::Outside => {}
            }
        }
    }
    strongest
}

pub(super) fn point_in_uv_loop(
    point: UvPoint,
    loop_polygon: &[UvPoint],
    tolerance: f64,
) -> TrimContainment {
    if loop_polygon.len() < 3 {
        return TrimContainment::Outside;
    }

    let Some(&last) = loop_polygon.last() else {
        return TrimContainment::Outside;
    };
    let mut previous = last;
    for &current in loop_polygon {
        if distance_to_uv_segment(point, previous, current) <= tolerance {
            return TrimContainment::Boundary;
        }
        previous = current;
    }

    let mut inside = false;
    previous = last;
    for &current in loop_polygon {
        let crosses_v = (current.v > point.v) != (previous.v > point.v);
        if crosses_v {
            let u_at_v = (previous.u - current.u) * (point.v - current.v)
                / (previous.v - current.v)
                + current.u;
            if point.u < u_at_v {
                inside = !inside;
            }
        }
        previous = current;
    }
    if inside {
        TrimContainment::Interior
    } else {
        TrimContainment::Outside
    }
}

fn distance_to_uv_segment(point: UvPoint, a: UvPoint, b: UvPoint) -> f64 {
    let ab_u = b.u - a.u;
    let ab_v = b.v - a.v;
    let ap_u = point.u - a.u;
    let ap_v = point.v - a.v;
    let len_sq = ab_u * ab_u + ab_v * ab_v;
    if len_sq <= f64::EPSILON {
        return ap_u.phypot(ap_v);
    }

    let t = ((ap_u * ab_u + ap_v * ab_v) / len_sq).clamp(0.0, 1.0);
    let closest = UvPoint {
        u: a.u + ab_u * t,
        v: a.v + ab_v * t,
    };
    (point.u - closest.u).phypot(point.v - closest.v)
}

/// A raw (un-unwrapped) loop boundary sample, flagged when the loop
/// traversal reaches it by crossing a parametrically degenerate row
/// with a period-sized branch jump (sphere pole, cone apex).
pub(super) struct RawLoopSample {
    pub(super) uv: UvPoint,
    pub(super) row_jump_before: bool,
}

/// Assemble a loop's UV trim polygon from raw samples.
///
/// Default assembly is chain-continuous unwrapping: each sample folds
/// to the branch of the previous point (the first anchors against the
/// query). That is correct for every loop that stays on one branch —
/// unwrapping against the query instead folds half-period loops into
/// self-overlapping polygons (measured: laptop-stand phantom
/// self-intersection), and tearing at pole crossings breaks
/// pole-touching octant caps (measured: rounded-cube corner sphere
/// classified far-side azimuths Interior).
///
/// The exception is a loop whose chains connect ONLY through
/// degenerate rows and net a full period — the 1-face sphere's
/// meridian seam loop. Pure folding collapses that polygon to a
/// zero-area strip (every query classifies Outside, which made the
/// material-sense resolver unsampleable). For those loops the chains
/// after a pole crossing keep their RAW branch, with the implied
/// segments along the degenerate rows serving as the (3D-zero-length)
/// bridges. The raw variant is used ONLY when the folded polygon is
/// area-degenerate and the closure jump is licensed by degenerate
/// rows, so every previously-served polygon assembles bit-identically.
pub(super) fn assemble_periodic_polygon(
    raw: &[RawLoopSample],
    query: UvPoint,
    periods: Periods,
    closure_on_degenerate_rows: bool,
) -> Vec<UvPoint> {
    let chain_starts: Vec<usize> = raw
        .iter()
        .enumerate()
        .filter_map(|(i, s)| s.row_jump_before.then_some(i))
        .collect();

    let Some(period_u) = periods.0 else {
        let mut polygon = Vec::with_capacity(raw.len());
        for s in raw {
            let reference = polygon.last().copied().unwrap_or(query);
            push_distinct_uv(&mut polygon, unwrap_uv_for_query(s.uv, reference, periods));
        }
        return polygon;
    };
    // `raw_branch_chains`: (chain start, extra whole periods) — a
    // listed chain re-enters on its raw branch shifted by that many
    // periods.
    let assemble = |raw_branch_chains: &[(usize, f64)]| -> Vec<UvPoint> {
        let mut polygon: Vec<UvPoint> = Vec::with_capacity(raw.len());
        let mut anchor_k = 0.0_f64;
        for (i, s) in raw.iter().enumerate() {
            let reference = polygon.last().copied().unwrap_or(query);
            let folded = unwrap_uv_for_query(s.uv, reference, periods);
            if i == 0 {
                anchor_k = ((folded.u - s.uv.u) / period_u).round();
                push_distinct_uv(&mut polygon, folded);
                continue;
            }
            if let Some(&(_, extra)) = raw_branch_chains
                .iter()
                .find(|(start, _)| s.row_jump_before && *start == i)
            {
                // Bridge along the degenerate row: enter the row at the
                // previous chain's branch, exit at this chain's raw
                // branch (shifted by the loop's query anchoring).
                push_distinct_uv(&mut polygon, folded);
                let v = unwrap_uv_for_query(s.uv, reference, (None, periods.1)).v;
                push_distinct_uv(
                    &mut polygon,
                    UvPoint {
                        u: s.uv.u + (anchor_k + extra) * period_u,
                        v,
                    },
                );
                continue;
            }
            push_distinct_uv(&mut polygon, folded);
        }
        polygon
    };

    let folded_polygon = assemble(&[]);
    if chain_starts.is_empty() || chain_starts.len() > 4 {
        return folded_polygon;
    }

    let closure_ok = |polygon: &[UvPoint]| -> bool {
        match (polygon.first(), polygon.last()) {
            (Some(a), Some(b)) => {
                (a.u - b.u).abs() <= period_u * 0.5 + 1.0e-9 || closure_on_degenerate_rows
            }
            _ => false,
        }
    };
    let area = |polygon: &[UvPoint]| -> f64 {
        let mut sum = 0.0;
        for (i, a) in polygon.iter().enumerate() {
            let b = &polygon[(i + 1) % polygon.len()];
            sum += a.u * b.v - b.u * a.v;
        }
        sum * 0.5
    };

    // Degenerate rows the loop crosses (or closes on): a polygon that
    // walks a seam down to one and straight back up the same line has
    // a zero-width slit there — the seam's two sides are a period apart
    // in the chart, so no true trim retraces itself at a pole. Area
    // alone misses it once other edges give the polygon area (measured:
    // a sphere whose cutout straddles the seam folded both seam sides
    // onto u = 2π, the cutout's two halves supplying area, and every
    // query on the face read inverted, PK-1057).
    let mut row_ats: Vec<f64> = chain_starts.iter().map(|&i| raw[i].uv.v).collect();
    if closure_on_degenerate_rows && let Some(first) = raw.first() {
        row_ats.push(first.uv.v);
    }
    let sound = |polygon: &[UvPoint]| -> bool {
        polygon.len() >= 3
            && closure_ok(polygon)
            && area(polygon).abs() > 1.0e-9
            && !retraces_at_rows(polygon, &row_ats, (period_u, periods.1))
    };

    if sound(&folded_polygon) {
        return folded_polygon;
    }
    // A variant must also stay within one u-period: a face's trim
    // covers each point of its surface once, so a polygon wider than
    // the period bridged a pole row the wrong way, its cutouts bulging
    // out of the strip instead of into it (measured on the straddling
    // cutout above: the −period bridge spanned 7.58 in u and read every
    // cutout point Interior). Variants arise only at pole crossings,
    // never on the multi-turn helical charts that legitimately span
    // several periods.
    let one_period = |polygon: &[UvPoint]| -> bool {
        let (lo, hi) = polygon
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.u), hi.max(p.u))
            });
        hi - lo <= period_u * (1.0 + LEAP)
    };

    // Folded polygon is area-degenerate (or tears its closure):
    // enumerate raw-branch assignments for the pole-separated chains,
    // all-fold first, and serve the first valid non-degenerate variant.
    let m = chain_starts.len();
    for mask in 1u32..(1 << m) {
        let selected: Vec<(usize, f64)> = chain_starts
            .iter()
            .enumerate()
            .filter(|(bit, _)| (mask >> bit) & 1 == 1)
            .map(|(_, &idx)| (idx, 0.0))
            .collect();
        let candidate = assemble(&selected);
        if sound(&candidate) && one_period(&candidate) {
            return candidate;
        }
    }
    // A loop that walks a seam down to a pole and back up on the SAME
    // raw branch (both seam pcurves at u = 0, a spherical dimple whose
    // cap holds the pole) has no branch to fall back on: the second
    // copy belongs a whole period over, closing the cap along the pole
    // row (PK-792: every point of such a cap read Outside).
    for &start in &chain_starts {
        for extra in [-1.0, 1.0] {
            let candidate = assemble(&[(start, extra)]);
            if sound(&candidate) && one_period(&candidate) {
                return candidate;
            }
        }
    }
    folded_polygon
}

/// Whether `polygon` (cyclic) turns straight back on itself at a vertex
/// on one of the degenerate `rows` (its v; on a v-periodic chart any
/// period image): the incoming and outgoing segments anti-parallel. Two
/// trims meet at a pole each at the longitude it was fitted to, 4e-10 apart
/// on a turned ball: a step along the row short of a leap is no segment.
fn retraces_at_rows(
    polygon: &[UvPoint],
    rows: &[f64],
    (period_u, period_v): (f64, Option<f64>),
) -> bool {
    let n = polygon.len();
    let level = |v: f64, r: f64| {
        let d = v - r;
        let d = period_v.map_or(d, |p| d - (d / p).round() * p);
        d.abs() <= 1.0e-9
    };
    let on_row = |v: f64| rows.iter().any(|&r| level(v, r));
    // The nearest vertex distinct from `polygon[k]` stepping by `step`.
    let distinct = |k: usize, step: usize| -> Option<UvPoint> {
        let p = polygon[k];
        (1..n).map(|j| polygon[(k + j * step) % n]).find(|q| {
            let along_the_row = level(q.v, p.v) && (q.u - p.u).abs() <= LEAP * period_u;
            !along_the_row && (q.u - p.u).phypot(q.v - p.v) > 1.0e-12
        })
    };
    (0..n).any(|k| {
        let p = polygon[k];
        if !on_row(p.v) {
            return false;
        }
        let (Some(prev), Some(next)) = (distinct(k, n - 1), distinct(k, 1)) else {
            return false;
        };
        let (a_u, a_v) = (p.u - prev.u, p.v - prev.v);
        let (b_u, b_v) = (next.u - p.u, next.v - p.v);
        let (la, lb) = (a_u.phypot(a_v), b_u.phypot(b_v));
        a_u * b_u + a_v * b_v <= -(1.0 - 1.0e-9) * la * lb
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    /// A v-seam-crossing torus trim: the loop's coherent (chain-
    /// unwrapped) polygon spans v ∈ [5.8, 6.9] — beyond the canonical
    /// cell. A query at the canonical image v = 0.35 lies inside only
    /// via its +τ period image; u-only image search misses it (the
    /// measured pk305 phantom-SelfIntersection class, inverted: here
    /// the miss direction is a false OUTSIDE, the boolean fixture hit
    /// the paired false INTERIOR from the torn polygon).
    #[test]
    fn v_periodic_image_found_for_seam_crossing_loop() {
        let polygon = [
            UvPoint { u: 1.0, v: 5.8 },
            UvPoint { u: 2.0, v: 5.8 },
            UvPoint { u: 2.0, v: 6.9 },
            UvPoint { u: 1.0, v: 6.9 },
        ];
        let query = UvPoint { u: 1.5, v: 0.35 };
        assert_eq!(
            point_in_uv_loop_periodic(query, &polygon, 1.0e-9, (Some(TAU), Some(TAU))),
            TrimContainment::Interior,
            "query's +tau v-image lies inside the seam-crossing loop"
        );
        assert_eq!(
            point_in_uv_loop_periodic(query, &polygon, 1.0e-9, (Some(TAU), None)),
            TrimContainment::Outside,
            "without v-periodicity the canonical query is outside"
        );
    }

    /// A ball's seam, down one side and up the other a period on, its trims
    /// fitted apart: they meet 4e-10 out at each pole. Folded onto one side
    /// they have an area of 1.3e-9 and bounded nothing.
    #[test]
    fn a_seam_whose_trims_meet_a_hair_apart_is_not_a_slit() {
        use std::f64::consts::PI;
        let at = |u: f64, v: f64, row_jump_before: bool| RawLoopSample {
            uv: UvPoint { u, v },
            row_jump_before,
        };
        let raw = [
            at(0.0612330408, 0.0, false),
            at(0.0612330406, PI, false),
            at(0.0612330400 + TAU, PI, true),
            at(0.0612330404 + TAU, 0.0, false),
        ];
        let query = UvPoint { u: 2.0, v: 1.0 };
        let periods = (Some(TAU), None);
        let polygon = assemble_periodic_polygon(&raw, query, periods, true);
        assert_eq!(
            point_in_uv_loop_periodic(query, &polygon, 1.0e-9, periods),
            TrimContainment::Interior
        );
    }

    /// Bi-axis chain unwrapping: a sample one period away in v snaps
    /// to the branch of its reference point.
    #[test]
    fn unwrap_resolves_v_branch_against_reference() {
        let reference = UvPoint { u: 1.0, v: 6.0 };
        let sample = UvPoint { u: 1.0, v: 0.2 };
        let unwrapped = unwrap_uv_for_query(sample, reference, (Some(TAU), Some(TAU)));
        assert!((unwrapped.v - (0.2 + TAU)).abs() < 1.0e-12);
        let clamped = unwrap_uv_for_query(sample, reference, (Some(TAU), None));
        assert!((clamped.v - 0.2).abs() < 1.0e-12);
    }
}
