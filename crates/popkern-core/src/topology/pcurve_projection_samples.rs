//! The fractions of an edge's curve its projection is sampled at.

use crate::geometry::curve::{CurveGeometry, CurveOnEdge};

use super::{MAX_LOCAL_SAMPLES, MIN_SEGMENT_SPANS, PROJECTION_SAMPLES};

/// Knots nearer than this part of the edge are one.
const ONE_KNOT: f64 = 1e-9;

/// The fractions of an edge curve's own knots within `(t_lo, t_hi)`, its ends
/// with them, no interval over twice its neighbour. A fitted curve has its
/// knots where it bends: samples evenly spread missed the turn a curve makes
/// beside a tangent crossing, 4e-3 from its end, and so did doubling them.
/// None for a curve of so few knots that they say less than even samples.
pub(super) fn bending_fractions(
    curve_on_edge: &CurveOnEdge,
    (t_lo, t_hi): (f64, f64),
) -> Option<Vec<f64>> {
    let CurveGeometry::Nurbs(nurbs) = &curve_on_edge.geometry else {
        return None;
    };
    let span = t_hi - t_lo;
    if span == 0.0 || span.is_nan() {
        return None;
    }
    let inside = nurbs.knots.iter().map(|k| (k - t_lo) / span);
    let mut fractions: Vec<f64> = inside
        .filter(|&f| f > ONE_KNOT && f < 1.0 - ONE_KNOT)
        .chain([0.0, 1.0])
        .collect();
    fractions.sort_by(f64::total_cmp);
    fractions.dedup_by(|b, a| *b - *a <= ONE_KNOT);
    (fractions.len() > PROJECTION_SAMPLES).then(|| graded(fractions))
}

/// Curve fractions of the edge curve's parametric breakpoints inside
/// `(t_lo, t_hi)`, ascending: knots of a NURBS edge curve whose
/// multiplicity reaches its degree (C0 in the parameter).
pub(in crate::topology) fn breakpoint_fractions(
    curve_on_edge: &CurveOnEdge,
    (t_lo, t_hi): (f64, f64),
) -> Vec<f64> {
    let CurveGeometry::Nurbs(nurbs) = &curve_on_edge.geometry else {
        return Vec::new();
    };
    let span = t_hi - t_lo;
    if span == 0.0 || span.is_nan() {
        return Vec::new();
    }
    let mut fractions = Vec::new();
    let mut k = 0;
    while k < nurbs.knots.len() {
        let knot = nurbs.knots[k];
        let multiplicity = nurbs.knots[k..].iter().take_while(|&&x| x == knot).count();
        let f = (knot - t_lo) / span;
        if multiplicity >= nurbs.degree && f > 1e-9 && f < 1.0 - 1e-9 {
            fractions.push(f);
        }
        k += multiplicity;
    }
    fractions.sort_by(f64::total_cmp);
    fractions
}

/// Sample fractions: `spans[i]` uniform steps in segment `i` of
/// `[0, breaks..., 1]`, segment bounds shared once.
pub(in crate::topology) fn segment_fractions(breaks: &[f64], spans: &[usize]) -> Vec<f64> {
    let bounds: Vec<f64> = std::iter::once(0.0)
        .chain(breaks.iter().copied())
        .chain(std::iter::once(1.0))
        .collect();
    let mut fractions = vec![0.0];
    for (pair, &n) in bounds.windows(2).zip(spans) {
        fractions.extend((1..=n).map(|i| pair[0] + (pair[1] - pair[0]) * i as f64 / n as f64));
    }
    fractions
}

/// Initial span count per segment: the historical sample budget spread
/// by segment length, at least `MIN_SEGMENT_SPANS` each.
pub(in crate::topology) fn initial_spans(breaks: &[f64]) -> Vec<usize> {
    let bounds: Vec<f64> = std::iter::once(0.0)
        .chain(breaks.iter().copied())
        .chain(std::iter::once(1.0))
        .collect();
    bounds
        .windows(2)
        .map(|w| {
            let share = (PROJECTION_SAMPLES - 1) as f64 * (w[1] - w[0]);
            (share.round() as usize).max(MIN_SEGMENT_SPANS)
        })
        .collect()
}

/// `fractions` with every interval more than twice a neighbour's
/// halved until none is: a cubic through samples graded more steeply
/// rings between them.
pub(super) fn graded(mut fractions: Vec<f64>) -> Vec<f64> {
    loop {
        let len: Vec<f64> = fractions.windows(2).map(|w| w[1] - w[0]).collect();
        let wide: Vec<usize> = (0..len.len())
            .filter(|&i| {
                let left = i.checked_sub(1).map(|j| len[j]);
                let right = len.get(i + 1).copied();
                [left, right]
                    .into_iter()
                    .flatten()
                    .any(|n| len[i] > 2.0 * n)
            })
            .collect();
        if wide.is_empty() || fractions.len() >= MAX_LOCAL_SAMPLES {
            return fractions;
        }
        for &i in wide.iter().rev() {
            let mid = 0.5 * (fractions[i] + fractions[i + 1]);
            fractions.insert(i + 1, mid);
        }
    }
}

/// Each interval of `fractions` at its start and three quarter points,
/// then the last fraction: gaps over the result's intervals come four
/// to an interval of `fractions`.
pub(super) fn dense_fractions(fractions: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(4 * fractions.len());
    for w in fractions.windows(2) {
        for k in 0..4 {
            out.push(w[0] + (w[1] - w[0]) * f64::from(k) / 4.0);
        }
    }
    out.extend(fractions.last().copied());
    out
}
