//! The one measure's searches (split from `tolerance_measure.rs` under
//! the line budget): refining a station maximum, a bracket minimum, and
//! the trace-direction check, and the scan that finds what to refine.

use super::{REFINE_ITERATIONS, REFINED_PEAKS};
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::pcurve::Pcurve;

/// Offset of the interior stations within their spans: the golden
/// fraction, so no station falls on a node of any uniform or dyadic
/// subdivision of the fin.
const STATION_PHASE: f64 = 0.381_966_011_250_105_1;

/// The fractions a fin is read at with `n` stations: both ends, and one
/// station inside each of `n` equal spans at the golden phase. Producers
/// fit by fraction at uniform and doubled nodes (the projected pcurve's
/// interpolation, up to 4096 samples): stations at `i / n` all fell on
/// such nodes, where the fit is exact, and read 1e-12 where the fit
/// strayed 1e-5 between them.
pub(super) fn station_fractions(n: usize) -> Vec<f64> {
    let n = n.max(1);
    std::iter::once(0.0)
        .chain((0..n).map(|k| (k as f64 + STATION_PHASE) / n as f64))
        .chain(std::iter::once(1.0))
        .collect()
}

/// Most stations a fin's screen reads by its knot spans.
const MAX_SPAN_STATIONS: usize = 4096;

/// Stations enough to put two in every knot span of the fin's curve
/// (over its window) and of its pcurve: a spline strays within a span,
/// and one strays most in the spans an end control point moved to meet
/// a vertex bends. A projected pcurve's 352 spans read at 64 stations
/// left a hook 1e-5 off inside its first span unseen (the census audit's
/// 1024 found it). Zero for curves without knots.
pub(super) fn span_stations(curve: &CurveOnEdge, pcurve: &Pcurve) -> usize {
    let spans = |n: &NurbsCurve, lo: f64, hi: f64| {
        let mut count = 0usize;
        let mut last = f64::NEG_INFINITY;
        for &k in &n.knots {
            if k > lo && k < hi && k > last {
                count += 1;
                last = k;
            }
        }
        count + 1
    };
    let on_curve = match &curve.geometry {
        CurveGeometry::Nurbs(n) => spans(
            n,
            curve.t_start.min(curve.t_end),
            curve.t_start.max(curve.t_end),
        ),
        _ => 0,
    };
    let on_pcurve = pcurve.as_nurbs().map_or(0, |n| {
        let (a, b) = pcurve.parameter_range();
        spans(n, a.min(b), a.max(b))
    });
    (2 * on_curve.max(on_pcurve)).min(MAX_SPAN_STATIONS)
}

/// The bracket around station `i`: from its predecessor to its successor.
fn bracket(fracs: &[f64], i: usize) -> (f64, f64) {
    let last = fracs.len().saturating_sub(1);
    (fracs[i.saturating_sub(1)], fracs[(i + 1).min(last)])
}

/// Station maxima a pass scans with its guide before refining: dense
/// fits ripple once a span at nearly one height, and the two highest
/// station readings were not the two highest ripples (a fin read 6.6e-6
/// at its peaks where a ripple between them stood 9.2e-6 off).
const SCANNED_PEAKS: usize = 32;

/// Sub-stations across a scanned bracket, two stations either side of
/// its station maximum (eight to a station). Golden section assumes one
/// bump: a fit oscillating inside a bracket converged on a side bump at
/// 1.0e-5 beside a spike of 2.8e-5 a sixth of a span wide; and a ripple
/// faster than the stations stood 6.4e-6 off between two stations
/// neither a maximum, one station from one reading 4.2e-6.
const BRACKET_SCAN: usize = 32;

/// Stations either side of a station maximum its scan covers.
const SCAN_REACH: usize = 2;

/// Sub-stations into each end bracket, halving toward the end: an end
/// control point moved to meet a vertex bends the spline right beside
/// it (hooks 3e-6 off within the first 5e-4 of a fin whose first
/// interior station stood at 1e-3 read 9e-8).
const END_SCAN: usize = 12;

/// A place worth refining: the guide's value at its best scanned point
/// `at`, and the sub-bracket `[lo, hi]` around it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Candidate {
    value: f64,
    at: f64,
    lo: f64,
    hi: f64,
}

/// Where a function read at `fracs` (station values `values` of the
/// cheap `guide`) may peak: both end brackets, scanned at sub-stations
/// halving toward the end, and the [`SCANNED_PEAKS`] largest station
/// maxima past `scan_above`, scanned at [`BRACKET_SCAN`] sub-stations
/// across [`SCAN_REACH`] stations either side; best first.
pub(super) fn scan_candidates(
    values: &[f64],
    fracs: &[f64],
    scan_above: f64,
    guide: &impl Fn(f64) -> f64,
) -> Vec<Candidate> {
    let n = values.len();
    let mut out = Vec::new();
    let finite = |v: f64| if v.is_finite() { v } else { 0.0 };
    if n >= 3 {
        for (edge, inner) in [(fracs[0], fracs[1]), (fracs[n - 1], fracs[n - 2])] {
            // xs[0] beside the inner station, xs[END_SCAN - 1] beside the end.
            let xs: Vec<f64> = (1..=END_SCAN)
                .map(|k| edge + (inner - edge) * 0.5_f64.powi(k as i32))
                .collect();
            let reads: Vec<f64> = xs.iter().map(|&x| finite(guide(x))).collect();
            let j = (0..xs.len())
                .max_by(|&a, &b| reads[a].total_cmp(&reads[b]))
                .unwrap_or(0);
            let outer = if j == 0 { inner } else { xs[j - 1] };
            let near = xs.get(j + 1).copied().unwrap_or(edge);
            out.push(Candidate {
                value: reads[j],
                at: xs[j],
                lo: outer.min(near),
                hi: outer.max(near),
            });
        }
    }
    let mut peaks: Vec<usize> = (0..n)
        .filter(|&i| {
            let v = values[i];
            v.is_finite()
                && v > scan_above
                && (i == 0 || v >= values[i - 1])
                && (i + 1 == n || v >= values[i + 1])
        })
        .collect();
    peaks.sort_by(|&x, &y| values[y].total_cmp(&values[x]));
    for &i in peaks.iter().take(SCANNED_PEAKS) {
        let (lo, hi) = (
            fracs[i.saturating_sub(SCAN_REACH)],
            fracs[(i + SCAN_REACH).min(n - 1)],
        );
        let h = (hi - lo) / BRACKET_SCAN as f64;
        let mut best = (values[i], fracs[i]);
        for k in 1..BRACKET_SCAN {
            let x = lo + h * k as f64;
            let v = finite(guide(x));
            if v > best.0 {
                best = (v, x);
            }
        }
        out.push(Candidate {
            value: best.0,
            at: best.1,
            lo: (best.1 - h).max(lo),
            hi: (best.1 + h).min(hi),
        });
    }
    out.sort_by(|a, b| b.value.total_cmp(&a.value));
    out
}

/// The largest value of `g` over `candidates`: `g` read at each one's
/// point, and the [`REFINED_PEAKS`] highest of those refined over their
/// sub-brackets. The guide only places candidates, `g` ranks them: a
/// guide may read high where `g` does not (matched distances beside an
/// end whose parametrization differs from its image's took both
/// refinements from a peak 6.4e-6 off, read 4.2e-6). A candidate whose
/// `g` reads at or under `refine_above` is not refined, as the screen
/// leaves its stations unrefined under it.
pub(super) fn refine_candidates(
    candidates: &[Candidate],
    refine_above: f64,
    g: &impl Fn(f64) -> f64,
    bound: Bound<'_>,
) -> f64 {
    let mut read: Vec<(f64, &Candidate)> = candidates
        .iter()
        .map(|c| {
            let at = g(c.at);
            (if at.is_finite() { at } else { 0.0 }, c)
        })
        .collect();
    read.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut best = read.first().map_or(0.0, |r| r.0);
    for &(at, c) in read.iter().take(REFINED_PEAKS) {
        if at > refine_above {
            best = best.max(bounded_max(c.lo, c.hi, g, bound).max(at));
        }
    }
    best
}

/// An upper bound of the function refined: matched distances bound
/// point-set ones at every fraction.
pub(super) type Bound<'a> = Option<&'a dyn Fn(f64) -> f64>;

/// [`golden_max`] of `g` over `[lo, hi]`, held under the refined maximum
/// of `bound` there when given: the final bracket's padding is no rise
/// of a function that jumps between nearest-point basins (a reference
/// read 8.2e-6 where no matched distance on 65536 stations passed
/// 4.3e-6).
fn bounded_max(lo: f64, hi: f64, g: &impl Fn(f64) -> f64, bound: Bound<'_>) -> f64 {
    let v = golden_max(lo, hi, g);
    bound.map_or(v, |b| v.min(golden_max(lo, hi, &|x| b(x))))
}

/// The largest value of `g` over `[0, 1]`, from its station values
/// `values` (at fractions `fracs`), refining the [`REFINED_PEAKS`] largest
/// station maxima by golden section on values over their neighbouring
/// stations. A refinement may only raise the station value; the result
/// is padded by the final bracket's spread.
pub(super) fn refine_peaks(
    values: &[f64],
    fracs: &[f64],
    refine_above: f64,
    g: &impl Fn(f64) -> f64,
    bound: Bound<'_>,
) -> f64 {
    let n = values.len();
    let mut best = values
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0, f64::max);
    if best <= refine_above {
        return best;
    }
    let mut peaks: Vec<usize> = (0..n)
        .filter(|&i| {
            let v = values[i];
            v.is_finite() && (i == 0 || v >= values[i - 1]) && (i + 1 == n || v >= values[i + 1])
        })
        .collect();
    peaks.sort_by(|&x, &y| values[y].total_cmp(&values[x]));
    for &i in peaks.iter().take(REFINED_PEAKS) {
        let (lo, hi) = bracket(fracs, i);
        best = best.max(bounded_max(lo, hi, g, bound));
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

/// Golden-section iterations of a bracket minimum: a point on a curve
/// is a V-shaped minimum of its distance, first order in the parameter,
/// so the bracket must close to rounding (0.618^56 ~ 2e-12 of it); the
/// maximum's 24 left a radius-100 rim's closure 4e-4 off its own image.
const MIN_ITERATIONS: usize = 56;

/// Golden-section minimisation of `g` over `[lo, hi]`: the smallest
/// value evaluated, ends included.
pub(super) fn golden_min(lo: f64, hi: f64, g: &impl Fn(f64) -> f64) -> f64 {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - (b - a) * INV_PHI;
    let mut d = a + (b - a) * INV_PHI;
    let (mut gc, mut gd) = (g(c), g(d));
    let mut best = g(lo).min(g(hi)).min(gc).min(gd);
    for _ in 0..MIN_ITERATIONS {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_v_shaped_minimum_closes_to_rounding() {
        // Failing state: at the maximum's 24 iterations a point on a
        // radius-100 rim, a closed curve's end bracket of 2π/16 wide, read
        // 3.7e-4 off its own curve.
        let dist = |t: f64| 100.0 * (t - 0.3).abs();
        let d = golden_min(0.0, std::f64::consts::TAU / 16.0, &dist);
        assert!(d < 1e-8, "{d}");
    }

    /// The refined maximum of `g` read at `n` stations, as the screen
    /// reads it (guide and function one).
    fn screened(n: usize, g: &impl Fn(f64) -> f64) -> f64 {
        let fracs = station_fractions(n);
        let values: Vec<f64> = fracs.iter().map(|&f| g(f)).collect();
        let station_max = values.iter().copied().fold(0.0, f64::max);
        let candidates = scan_candidates(&values, &fracs, 0.0, g);
        station_max.max(refine_candidates(&candidates, 0.0, g, None))
    }

    /// A tent of `height` and half-width `w` at `c`.
    fn tent(x: f64, c: f64, w: f64, height: f64) -> f64 {
        (height * (1.0 - (x - c).abs() / w)).max(0.0)
    }

    #[test]
    fn a_spike_beside_a_wide_bump_in_one_bracket_is_found() {
        // Failing state: golden section over the station's bracket
        // converged on the wide bump (1.0e-5) beside a spike of 2.8e-5
        // a sixth of the bracket wide (a fit oscillating inside a span).
        let g = |x: f64| tent(x, 0.5, 0.01, 1e-5).max(tent(x, 0.512, 0.0026, 2.8e-5));
        let d = screened(64, &g);
        assert!(d > 2.7e-5, "{d}");
    }

    #[test]
    fn a_ripple_between_two_stations_neither_a_maximum_is_found() {
        // Failing state: a ripple faster than the stations stood 6.4e-6
        // off between two stations neither a maximum, one station from a
        // maximum reading 4.2e-6, and the bracket scan stopped short.
        let g = |x: f64| tent(x, 0.4825, 0.006, 6.4e-6).max(tent(x, 0.506, 0.03, 4.2e-6));
        let d = screened(64, &g);
        assert!(d > 6.3e-6, "{d}");
    }

    #[test]
    fn a_hook_beside_an_end_is_found() {
        // Failing state: a hook within the first 5e-4 of a fin whose
        // first interior station stood at 1e-3 read nothing past the
        // stations (9e-8 where it stood 3e-6 off), at either end.
        let g = |x: f64| tent(x, 1.2e-4, 1e-4, 3e-6) + 1e-8;
        assert!(screened(400, &g) > 2.9e-6);
        let h = |x: f64| g(1.0 - x);
        assert!(screened(400, &h) > 2.9e-6);
    }

    #[test]
    fn a_jumping_function_reads_no_higher_than_its_bound() {
        // Failing state: golden section's padding over a function that
        // jumps between nearest-point basins read 8.2e-6 where no matched
        // distance passed 4.3e-6. Here it jumps between 0 and 1e-6 under a
        // matched bound of 1e-6.
        let g = |x: f64| {
            if ((x * 1e7) as i64) % 2 == 0 {
                1e-6
            } else {
                0.0
            }
        };
        let matched = |_: f64| 1e-6;
        let c = [Candidate {
            value: 1e-6,
            at: 0.5,
            lo: 0.4,
            hi: 0.6,
        }];
        let bound = Some(&matched as &dyn Fn(f64) -> f64);
        assert!(refine_candidates(&c, 0.0, &g, bound) <= 1e-6 * (1.0 + 1e-12));
        assert!(refine_candidates(&c, 0.0, &g, None) > 1.5e-6, "control");
    }

    #[test]
    fn a_spike_beside_a_low_station_maximum_is_found_on_a_suspect_fin() {
        // Failing state: a fin reading 3.75e-7 at one end (past the
        // quarter of the reach, 2.5e-7) left a spike 1.05e-6 off unseen,
        // its nearest station maximum reading 1.5e-7, under the quarter.
        let q = 2.5e-7;
        let g = |x: f64| {
            tent(x, 0.001, 0.002, 3.75e-7)
                .max(tent(x, 0.5, 0.012, 1.5e-7))
                .max(tent(x, 0.508, 0.0012, 1.05e-6))
        };
        let read = |scan_above: f64| {
            let fracs = station_fractions(64);
            let values: Vec<f64> = fracs.iter().map(|&f| g(f)).collect();
            let candidates = scan_candidates(&values, &fracs, scan_above, &g);
            refine_candidates(&candidates, q, &g, None)
        };
        assert!(
            read(0.25 * q) > 1.0e-6,
            "scanned to a sixteenth of the reach"
        );
        assert!(read(q) < 1.0e-6, "control: scanned only past the quarter");
    }

    #[test]
    fn stations_never_fall_on_dyadic_nodes() {
        let f = station_fractions(64);
        assert_eq!((f[0], f[f.len() - 1], f.len()), (0.0, 1.0, 66));
        for &x in &f[1..f.len() - 1] {
            let scaled = x * 4096.0;
            assert!((scaled - scaled.round()).abs() > 1e-3, "{x}");
        }
    }
}
