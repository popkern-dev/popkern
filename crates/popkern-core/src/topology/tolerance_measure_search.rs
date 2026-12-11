//! The one measure's searches (split from `tolerance_measure.rs` under
//! the line budget): refining a station maximum, a bracket minimum, and
//! the trace-direction check.

use super::{REFINE_ITERATIONS, REFINED_PEAKS};

/// The largest value of `g` over `[0, 1]`, from its station values
/// `values` (step `step`), refining the [`REFINED_PEAKS`] largest
/// station maxima by golden section on values over their neighbouring
/// stations. A refinement may only raise the station value; the result
/// is padded by the final bracket's spread.
/// The largest value of `g` found by refining around the
/// [`REFINED_PEAKS`] largest local maxima of `values` (step `step`):
/// only `g`'s own values, never the guide's (the guide may bound `g` from
/// above, as matched distances bound point-set ones).
pub(super) fn refine_guided(values: &[f64], step: f64, g: &impl Fn(f64) -> f64) -> f64 {
    let n = values.len();
    let mut peaks: Vec<usize> = (0..n)
        .filter(|&i| {
            let v = values[i];
            v.is_finite() && (i == 0 || v >= values[i - 1]) && (i + 1 == n || v >= values[i + 1])
        })
        .collect();
    peaks.sort_by(|&x, &y| values[y].total_cmp(&values[x]));
    peaks
        .iter()
        .take(REFINED_PEAKS)
        .map(|&i| {
            let lo = (i as f64 - 1.0).max(0.0) * step;
            let hi = ((i + 1) as f64 * step).min(1.0);
            golden_max(lo, hi, g)
        })
        .fold(0.0, f64::max)
}

pub(super) fn refine_peaks(values: &[f64], step: f64, g: &impl Fn(f64) -> f64) -> f64 {
    let n = values.len();
    let mut best = values
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0, f64::max);
    let mut peaks: Vec<usize> = (0..n)
        .filter(|&i| {
            let v = values[i];
            v.is_finite() && (i == 0 || v >= values[i - 1]) && (i + 1 == n || v >= values[i + 1])
        })
        .collect();
    peaks.sort_by(|&x, &y| values[y].total_cmp(&values[x]));
    for &i in peaks.iter().take(REFINED_PEAKS) {
        let lo = (i as f64 - 1.0).max(0.0) * step;
        let hi = ((i + 1) as f64 * step).min(1.0);
        best = best.max(golden_max(lo, hi, g));
    }
    best
}

/// Golden-section maximisation of `g` over `[lo, hi]`, returning the
/// largest value evaluated plus the final bracket's spread.
fn golden_max(lo: f64, hi: f64, g: &impl Fn(f64) -> f64) -> f64 {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - (b - a) * INV_PHI;
    let mut d = a + (b - a) * INV_PHI;
    let (mut gc, mut gd) = (g(c), g(d));
    let mut best = gc.max(gd);
    for _ in 0..REFINE_ITERATIONS {
        if gc >= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - (b - a) * INV_PHI;
            gc = g(c);
            best = best.max(gc);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + (b - a) * INV_PHI;
            gd = g(d);
            best = best.max(gd);
        }
    }
    if best.is_finite() {
        best + (gc - gd).abs()
    } else {
        0.0
    }
}

/// Golden-section minimisation of `g` over `[lo, hi]`: the smallest
/// value evaluated, ends included.
pub(super) fn golden_min(lo: f64, hi: f64, g: &impl Fn(f64) -> f64) -> f64 {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - (b - a) * INV_PHI;
    let mut d = a + (b - a) * INV_PHI;
    let (mut gc, mut gd) = (g(c), g(d));
    let mut best = g(lo).min(g(hi)).min(gc).min(gd);
    for _ in 0..REFINE_ITERATIONS {
        if gc <= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - (b - a) * INV_PHI;
            gc = g(c);
            best = best.min(gc);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + (b - a) * INV_PHI;
            gd = g(d);
            best = best.min(gd);
        }
    }
    best
}

/// Whether nearest-trace parameters advance along the pcurve's own
/// direction (seam wraps allowed), as the pcurve deviation report
/// reads it.
pub(super) fn advances_forward(
    ts: impl Iterator<Item = f64>,
    range: (f64, f64),
    samples: usize,
) -> bool {
    let span = range.1 - range.0;
    let width = span.abs();
    if width <= 0.0 || width.is_nan() {
        return true;
    }
    let slack = width / (4.0 * samples.max(1) as f64);
    let mut previous: Option<f64> = None;
    for t in ts {
        if let Some(p) = previous {
            let delta = (t - p) * span.signum();
            if delta < -slack && delta > -width * 0.5 {
                return false;
            }
        }
        previous = Some(t);
    }
    true
}
