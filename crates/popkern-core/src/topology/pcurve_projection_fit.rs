//! Measured interpolation of projected pcurve samples (PK-555).
//!
//! A dense recompute projects samples of the edge curve into the face's
//! uv chart and interpolates them by curve FRACTION, so the pcurve runs
//! co-parameterized with its edge. Two fixed choices made that
//! interpolant unmeasured:
//! - a fixed 23 samples: a tilted drill's cylinder trim stood 7.7e-6
//!   off its edge (7.7x the model tolerance);
//! - one smooth cubic across the edge curve's parametric C0 knots: a
//!   rim written as rational quadratic arcs joined by double knots has
//!   a uv track with a derivative jump at each join; a single
//!   interpolant converges only linearly there and overshoots the
//!   trace (PK-558: 3.4e-4 off a tilted drill's exit rim, which no
//!   export rebuild within the declared accuracy could repair).
//!
//! The interpolant is therefore fitted PIECEWISE between the edge
//! curve's parametric breakpoints (C0 joins at those fractions), and
//! the sample density is doubled until the pcurve's surface image
//! follows the edge curve, as a point set, within a fraction of the
//! model's linear tolerance, the refinement stopping at the first
//! doubling that fails to halve the gap (a floor no sample count
//! moves: a vertex pinned off the curve's end).
//!
//! Uniform doubling cannot follow a track that turns fast in a short
//! stretch: a ring passing a sphere's pole within 1e-3 sweeps half a
//! turn of longitude within its distance from the pole, and 736
//! uniform samples left a rod's ring on a turned ball 1e-2 off its edge
//! (the union declined). Past the doublings, samples go where the image
//! strays (`locally_refined`): intervals straying past the target are
//! halved, the rest graded 2:1, judged co-parameterized at quarter
//! points, the better of the two fits kept (PK-1178).

use crate::geometry::curve::{CurveEval, CurveOnEdge};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{NurbsCurve, Point3};

#[path = "pcurve_projection_samples.rs"]
mod pcurve_projection_samples;
#[path = "pcurve_projection_turns.rs"]
mod pcurve_projection_turns;
use pcurve_projection_samples::{bending_fractions, dense_fractions, graded};
pub(super) use pcurve_projection_samples::{
    breakpoint_fractions, initial_spans, segment_fractions,
};
use pcurve_projection_turns::{turns_past_quarter, turns_sharply};

/// Samples of the historical fixed recompute (the OCCT default); the
/// initial sampling spreads this many over the segments.
pub(super) const PROJECTION_SAMPLES: usize = 23;
/// Doublings of each segment's span count while the gap converges:
/// 23 samples reach 736. Three (177) left a full-turn rim on a
/// radius-10 sphere 1e-3 off its edge — cubic interpolation error
/// falls 16× per doubling, from 1.5e-2 at 23 (PK-646).
const MAX_DOUBLINGS: usize = 5;
/// Fewest spans per segment (cubic interpolation needs four samples).
const MIN_SEGMENT_SPANS: usize = 3;
/// Initial gaps beyond this multiple of the target AND beyond
/// `MISFIT_EXTENT_FRACTION` of the edge's own extent may be a branch or
/// topology misfit on intermediate boolean bodies (measured up to 15)
/// rather than interpolation error: they are refined only while each
/// doubling at least halves them, as interpolation error does (cubic:
/// 16x). A gap that size can be interpolation error: a loop passing
/// 0.05 from a sphere's pole sweeps half a turn of longitude there,
/// and 23 samples left its pcurve 4.4e-2 off the edge (PK-1055).
const REFINABLE_GAP_FACTOR: f64 = 1.0e4;
/// A gap this fraction of the edge's chord extent or below is
/// interpolation error at any model scale: the absolute floor alone
/// shipped a radius-10 sphere's full-turn rim pcurve 1.5e-2 off its
/// edge unrefined (PK-646), recorded as an import tolerance.
const MISFIT_EXTENT_FRACTION: f64 = 1.0e-2;
/// Newton steps locating the edge-curve point nearest an image sample.
const NEAREST_NEWTON_STEPS: usize = 4;
/// Fraction of the linear tolerance the image may stray from the edge curve.
const PROJECTION_FIT_FRACTION: f64 = 0.1;
/// uv distance two pieces meet within at a breakpoint (one shared sample).
const JOIN_TOLERANCE: f64 = 1e-9;

/// Interpolate `points` (one per fraction of `segment_fractions(breaks,
/// spans)`) piecewise between the breakpoints, joined C0.
fn piecewise_interpolant(points: &[Point3], breaks: &[f64], spans: &[usize]) -> Option<NurbsCurve> {
    let fractions = segment_fractions(breaks, spans);
    if points.len() != fractions.len() {
        return None;
    }
    let mut start = 0;
    let mut joined: Option<NurbsCurve> = None;
    for &n in spans {
        let end = start + n;
        let (pts, params) = (points.get(start..=end)?, fractions.get(start..=end)?);
        let degree = 3.min(pts.len() - 1);
        let piece = crate::geometry::fitting::fit_curve(pts, params, degree, pts.len()).ok()?;
        joined = Some(match joined {
            None => piece,
            Some(left) => left.concatenate_clamped(&piece, JOIN_TOLERANCE).ok()?,
        });
        start = end;
    }
    joined
}

/// The recompute pcurve through projected samples (see the module
/// docs). `sample` projects the samples at the given curve fractions,
/// returning one uv point per fraction or fewer when a projection
/// failed. `None` when the initial sampling cannot be interpolated.
pub(super) fn measured_projection_interpolant(
    surface: &SurfaceGeometry,
    curve_on_edge: &CurveOnEdge,
    (t_lo, t_hi): (f64, f64),
    linear_tolerance: f64,
    sample: &dyn Fn(&[f64]) -> Vec<Point3>,
) -> Option<NurbsCurve> {
    let breaks = breakpoint_fractions(curve_on_edge, (t_lo, t_hi));
    let mut spans = initial_spans(&breaks);
    let points = sample(&segment_fractions(&breaks, &spans));
    let Some(mut best) = piecewise_interpolant(&points, &breaks, &spans) else {
        // A walk that dropped samples: the historical interpolant over
        // the surviving samples, unrefined.
        return uniform_interpolant(&points);
    };
    let target = PROJECTION_FIT_FRACTION * linear_tolerance;
    let mut best_gap = image_gap(&best, surface, curve_on_edge, (t_lo, t_hi), &breaks, &spans);
    // A curve fitted to a bend is judged and sampled where it bends.
    let mut bent = None;
    if let Some(start) = bending_fractions(curve_on_edge, (t_lo, t_hi)) {
        let judge = dense_fractions(&start);
        let range = (t_lo, t_hi);
        let gap =
            |f: &NurbsCurve| max_gap(&interval_gaps(f, surface, curve_on_edge, range, &judge));
        if gap(&best) <= target {
            return Some(best);
        }
        let how = (target, true);
        let refined = locally_refined(surface, curve_on_edge, range, &breaks, start, how, sample);
        if let Some((fit, _)) = refined {
            if gap(&fit) <= target {
                return Some(fit);
            }
            bent = Some((fit, judge));
        }
    }
    let extent = edge_extent(curve_on_edge, (t_lo, t_hi));
    let misfit_sized =
        best_gap > REFINABLE_GAP_FACTOR * target && best_gap > MISFIT_EXTENT_FRACTION * extent;
    let mut best_spans = spans.clone();
    // Whether any doubling improved the fit.
    let mut improved = false;
    for _ in 0..MAX_DOUBLINGS {
        if best_gap <= target {
            break;
        }
        spans.iter_mut().for_each(|n| *n *= 2);
        let samples = sample(&segment_fractions(&breaks, &spans));
        let Some(fit) = piecewise_interpolant(&samples, &breaks, &spans) else {
            break;
        };
        let gap = image_gap(&fit, surface, curve_on_edge, (t_lo, t_hi), &breaks, &spans);
        // Stop only when a doubling no longer improves the fit: the
        // former "must halve" rule quit a near-tangent tee's
        // intersection pcurves at 44 spans when the steep end spans
        // improved 1.05e-3 -> 8.5e-4, serving them 1.03e-4 off their
        // edges (PK-885); two more doublings reach 2e-7.
        if gap >= best_gap || (misfit_sized && gap > 0.5 * best_gap) {
            break;
        }
        (best, best_gap, best_spans, improved) = (fit, gap, spans.clone(), true);
    }
    // Where uniform doubling cannot follow the track (a ring passing a
    // sphere's pole sweeps half a turn of longitude within its distance
    // from the pole, PK-1178), samples go where the image strays.
    // Wherever the gap is interpolation error, not misfit-sized: a
    // tangent crossing's sharp turn leaves a cubic's overshoot that
    // doubling only moves (a cylinder's pcurve 1.8e-3 off at 23 samples
    // and no better at 45, scene 618, its turn hidden between samples).
    // A misfit-sized gap enters only where doubling followed the track
    // some way, or the chart has a singular row a sweep can turn round:
    // a gap no added samples move at all on a regular chart is a misfit
    // (a cube fillet's rails on an intermediate body, 2.8e-2 off a 0.1
    // edge at every density), while beside a pole doubling moves nothing
    // until its spans reach the sweep's length (a ring 1e-4 round the
    // pole, 0.1 off at 22 spans and not halved at 44, PK-1185).
    let singular =
        crate::geometry::chart::ChartDescriptor::has_singular_row(surface, linear_tolerance);
    if best_gap > target && (improved || singular || !misfit_sized) {
        let start = segment_fractions(&breaks, &best_spans);
        let range = (t_lo, t_hi);
        if let Some((fit, fractions)) = locally_refined(
            surface,
            curve_on_edge,
            range,
            &breaks,
            start,
            (target, !misfit_sized),
            sample,
        ) {
            // Judged with the doubling's fit on one dense set: midpoints
            // alone let a graded cubic stray between them.
            let judge = dense_fractions(&fractions);
            let gap =
                |f: &NurbsCurve| max_gap(&interval_gaps(f, surface, curve_on_edge, range, &judge));
            if gap(&fit) < gap(&best) {
                best = fit;
            }
        }
    }
    if let Some((fit, judge)) = bent {
        let range = (t_lo, t_hi);
        let gap =
            |f: &NurbsCurve| max_gap(&interval_gaps(f, surface, curve_on_edge, range, &judge));
        if gap(&fit) < gap(&best) {
            best = fit;
        }
    }
    Some(best)
}

/// Rounds of local refinement: enough to halve an interval of a
/// uniform sampling down to a sweep a millionth of the edge long and
/// then converge there.
const LOCAL_ROUNDS: usize = 40;
/// The most samples local refinement takes.
const MAX_LOCAL_SAMPLES: usize = 4096;

/// Refine `fractions` where the interpolant's image strays past
/// `target`: each round fits the samples piecewise between `breaks`,
/// judges each interval at its quarter points, halves those straying
/// within a tenth of the worst and grades the rest (no interval over
/// twice a neighbour), stopping when the rounds stall; the best fit and
/// its fractions.
fn locally_refined(
    surface: &SurfaceGeometry,
    curve_on_edge: &CurveOnEdge,
    range: (f64, f64),
    breaks: &[f64],
    mut fractions: Vec<f64>,
    (target, wait_turns): (f64, bool),
    sample: &dyn Fn(&[f64]) -> Vec<Point3>,
) -> Option<(NurbsCurve, Vec<f64>)> {
    let periods = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
    let mut best: Option<(NurbsCurve, f64, Vec<f64>)> = None;
    let mut history: Vec<f64> = Vec::new();
    let mut lagging = 0usize;
    for _ in 0..LOCAL_ROUNDS {
        let points = sample(&fractions);
        let fit = interpolant_at(&points, &fractions, breaks)?;
        let judge = dense_fractions(&fractions);
        let gaps = interval_gaps(&fit, surface, curve_on_edge, range, &judge);
        let interval_gap: Vec<f64> = gaps.chunks(4).map(max_gap).collect();
        let worst = max_gap(&interval_gap);
        // An interval past the target still turning the chart past a
        // quarter period is a sweep round a singular row its samples have
        // not reached: the image cannot settle there, or ringing beside
        // it, until the interval is as short as the sweep (a ring 1e-4
        // round a pole on an edge sampled at 0.14, ten halvings), so the
        // stall rule waits for it.
        let sweeping = interval_gap.iter().zip(points.windows(2)).any(|(&g, w)| {
            g > target && turns_past_quarter(periods, (w[0].x, w[0].y), (w[1].x, w[1].y))
        });
        // So is a sharp turn of the track: a tangent crossing opened by ten
        // tolerances turns its branch within 3e-3, a twentieth of the spacing;
        // the overshoot falls unevenly until samples reach it (1269 stalled).
        let turning = wait_turns
            && points
                .windows(3)
                .zip(interval_gap.windows(2))
                .any(|(w, g)| (g[0] > target || g[1] > target) && turns_sharply(periods, w));
        // Stalled: two rounds running no better than the best, or the
        // worst not halved in two rounds. One round may worsen: halving an
        // overshoot's intervals moves it first (4.34e-3 to 4.45e-3, then
        // 1.4e-3 and on to 8e-7, scene 187).
        let regressed = best.as_ref().is_some_and(|b| worst >= b.1);
        lagging = if regressed { lagging + 1 } else { 0 };
        let stalled =
            lagging >= 2 || history.len() >= 2 && worst > 0.5 * history[history.len() - 2];
        if stalled && !sweeping && !turning {
            break;
        }
        history.push(worst);
        // The intervals straying within a tenth of the worst: splitting
        // every one past the target at first doubled the whole edge,
        // which leaves a pole sweep where it was (a ring 1e-4 round the
        // pole: 6.8e-2 at 23 samples, 6.1e-2 at 45, PK-1185).
        let cut = target.max(0.1 * worst);
        if best.as_ref().is_none_or(|b| worst < b.1) {
            best = Some((fit, worst, fractions.clone()));
        }
        if worst <= target || fractions.len() >= MAX_LOCAL_SAMPLES {
            break;
        }
        let mut next = Vec::with_capacity(2 * fractions.len());
        for (w, &g) in fractions.windows(2).zip(&interval_gap) {
            next.push(w[0]);
            if g > cut {
                next.push(0.5 * (w[0] + w[1]));
            }
        }
        next.extend(fractions.last().copied());
        fractions = graded(next);
    }
    best.map(|(fit, _, fractions)| (fit, fractions))
}

/// The largest of `gaps` (nought for none).
fn max_gap(gaps: &[f64]) -> f64 {
    gaps.iter().copied().fold(0.0_f64, f64::max)
}

/// Interpolate `points` at `fractions` (ascending, holding every
/// breakpoint) piecewise between `breaks`, joined C0.
fn interpolant_at(points: &[Point3], fractions: &[f64], breaks: &[f64]) -> Option<NurbsCurve> {
    if points.len() != fractions.len() {
        return None;
    }
    let mut cuts: Vec<usize> = vec![0];
    for &b in breaks {
        let k = fractions.iter().position(|&f| (f - b).abs() <= 1e-12)?;
        cuts.push(k);
    }
    cuts.push(fractions.len() - 1);
    let mut joined: Option<NurbsCurve> = None;
    for w in cuts.windows(2) {
        let (pts, params) = (points.get(w[0]..=w[1])?, fractions.get(w[0]..=w[1])?);
        if pts.len() < 2 {
            return None;
        }
        let degree = 3.min(pts.len() - 1);
        let piece = crate::geometry::fitting::fit_curve(pts, params, degree, pts.len()).ok()?;
        joined = Some(match joined {
            None => piece,
            Some(left) => left.concatenate_clamped(&piece, JOIN_TOLERANCE).ok()?,
        });
    }
    joined
}

/// Per interval of `fractions`, the distance from the image of `fit`
/// at its midpoint to the edge curve at the same fraction (the
/// agreeing direction of the two): co-parameterized, as the mesher
/// pairs a canonical station's point with the pcurve at its fraction
/// (a fit on the curve as a point set but drifting in parameter failed
/// that round trip, its loop fell to private samples and the measured
/// volume lost 2e-5).
fn interval_gaps(
    fit: &NurbsCurve,
    surface: &SurfaceGeometry,
    curve_on_edge: &CurveOnEdge,
    (t_lo, t_hi): (f64, f64),
    fractions: &[f64],
) -> Vec<f64> {
    let curve = &curve_on_edge.geometry;
    let along = |reversed: bool| -> Vec<f64> {
        fractions
            .windows(2)
            .map(|w| {
                let f = 0.5 * (w[0] + w[1]);
                let uv = fit.point_at(f);
                let image = surface.point_at(uv.x, uv.y);
                let g = if reversed { 1.0 - f } else { f };
                curve.point_at(t_lo + (t_hi - t_lo) * g).distance_to(&image)
            })
            .collect()
    };
    let (a, b) = (along(false), along(true));
    if max_gap(&a) <= max_gap(&b) { a } else { b }
}

/// The edge curve's polygonal length over 32 chords.
fn edge_extent(curve_on_edge: &CurveOnEdge, (t_lo, t_hi): (f64, f64)) -> f64 {
    let at = |k: usize| {
        curve_on_edge
            .geometry
            .point_at(t_lo + (t_hi - t_lo) * k as f64 / 32.0)
    };
    (0..32).map(|k| at(k).distance_to(&at(k + 1))).sum()
}

/// The historical interpolant: uniform parameters over the samples.
fn uniform_interpolant(points: &[Point3]) -> Option<NurbsCurve> {
    if points.len() < 4 {
        return None;
    }
    let params: Vec<f64> = (0..points.len())
        .map(|i| i as f64 / (points.len() - 1) as f64)
        .collect();
    crate::geometry::fitting::fit_curve(points, &params, 3, points.len()).ok()
}

/// Largest distance from the pcurve's surface image to the edge curve
/// as a point set, at every mid-sample fraction: the nearest curve
/// point is found by Newton steps seeded at the same fraction (the
/// interpolant's parameterization may drift from the curve's near a
/// pinned vertex without moving its image off the curve).
fn image_gap(
    fit: &NurbsCurve,
    surface: &SurfaceGeometry,
    curve_on_edge: &CurveOnEdge,
    (t_lo, t_hi): (f64, f64),
    breaks: &[f64],
    spans: &[usize],
) -> f64 {
    let curve = &curve_on_edge.geometry;
    let (lo, hi) = (t_lo.min(t_hi), t_lo.max(t_hi));
    let fractions = segment_fractions(breaks, spans);
    // The walk's samples may run either way along the curve's
    // parameter: measure both correspondences, keep the agreeing one.
    let gap_along = |reversed: bool| {
        fractions
            .windows(2)
            .map(|w| {
                let f = 0.5 * (w[0] + w[1]);
                let uv = fit.point_at(f);
                let image = surface.point_at(uv.x, uv.y);
                let g = if reversed { 1.0 - f } else { f };
                let mut t = t_lo + (t_hi - t_lo) * g;
                for _ in 0..NEAREST_NEWTON_STEPS {
                    let d = curve.derivative_at(t, 1);
                    let speed = d.dot(&d);
                    if speed.is_nan() || speed <= 0.0 {
                        break;
                    }
                    t = (t - (curve.point_at(t) - image).dot(&d) / speed).clamp(lo, hi);
                }
                curve.point_at(t).distance_to(&image)
            })
            .fold(0.0_f64, f64::max)
    };
    gap_along(false).min(gap_along(true))
}

#[cfg(test)]
#[path = "pcurve_projection_fit_tests.rs"]
mod tests;
