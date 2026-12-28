//! Window trimming for marched surface-surface intersection traces.
//!
//! The march runs in windows padded by an entry band (see
//! `intersect_surfaces_with_handler`) so an out-of-window seed can walk
//! into the caller's windows — but the EMITTED curve must not overhang
//! them: callers key curve endpoints against their own trim windows.
//!
//! Dropping the outside samples alone leaves each trimmed end up to one
//! marching step SHORT of the window boundary. For analytic pairs the
//! windows carry 50% padding and the downstream UV clip computes exact
//! face crossings, so the slack is invisible. For a NURBS chart the
//! query window IS the chart, and a closed intersection loop cut at a
//! geometrically-closed chart's seam terminated ~5e-4 shy of the seam
//! on BOTH ends (measured: barrel wall × cube faces, PK-443) — the
//! merge graph minted two dangling endpoint nodes next to the exact
//! edge-pierce node and the interior-graze filter discarded the whole
//! loop. Refining each trimmed end onto the exact window boundary with
//! the pinned Newton solve makes the record terminate ON the seam
//! point, where endpoint node adoption finds the existing junction.

use super::surface_surface_window_dips::{HALVINGS, Windows, stands_between};
use crate::geometry::intersection::marching::marching_newton::newton_boundary_crossing;
use crate::geometry::intersection::marching::{
    BoundaryPin, MarchSample, march_periods, window_covers_period, wrap_parameter,
};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// Trim leading/trailing samples outside the caller's windows in a
/// non-periodic direction, refining each trimmed end onto the exact
/// window boundary when the pinned Newton solve converges. On solve
/// failure (curve tangent to the boundary, no convergence) the end
/// keeps the unrefined inside sample — the pre-existing behavior.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_to_windows(
    samples: &[MarchSample],
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    // A chart closed round its window, a geometrically closed NURBS one
    // too, wraps in the march, so it is never trimmed here: the period-jump
    // splitter cuts those records at the seam with the refined crossing
    // instead. A window of less than the period bounds the curve like any
    // other: untrimmed, one ran 8e-8 past a strip's side.
    let [(pu1, pv1), (pu2, pv2)] = march_periods(surface1, surface2);
    let round = |window: (f64, f64), period: Option<f64>| {
        period.is_some_and(|p| window_covers_period(window, p))
    };
    let (periodic_u1, periodic_v1) = (round(u1_range, pu1), round(v1_range, pv1));
    let (periodic_u2, periodic_v2) = (round(u2_range, pu2), round(v2_range, pv2));
    let windows = Windows {
        surfaces: (surface1, surface2),
        ranges: [u1_range, v1_range, u2_range, v2_range],
        free: [periodic_u1, periodic_v1, periodic_u2, periodic_v2],
    };
    let outside = |s: &MarchSample| windows.outside(s);
    // A curve running along a window's edge strays over it by rounding, and
    // is on it: read as outside, its samples were trimmed as far as the next
    // that happened to round inwards, 0.1 short of the face's corner (XK-V
    // 13764, the wall of a block under a domed cap).
    let samples: Vec<MarchSample> = samples
        .iter()
        .map(|s| on_window_edge(s, &windows, tolerance))
        .collect();
    let samples = windows.with_dips(samples, tolerance);
    let Some(start) = samples.iter().position(|s| !outside(s)) else {
        return Vec::new();
    };
    let end = samples.len() - samples.iter().rev().position(|s| !outside(s)).unwrap_or(0);

    let refine = |outside_sample: &MarchSample, inside_sample: &MarchSample| {
        refine_window_crossing(outside_sample, inside_sample, &windows, tolerance)
    };

    let trace = crate::trace::trace_enabled("trim-refine");
    let mut trimmed: Vec<MarchSample> = Vec::with_capacity(end - start + 2);
    if start > 0 {
        let refined = refine(&samples[start - 1], &samples[start]);
        if trace {
            eprintln!(
                "  [trim-refine] lead: cut {} sample(s), refine {}",
                start,
                if refined.is_some() { "ok" } else { "DECLINED" }
            );
        }
        if let Some(refined) = refined {
            trimmed.push(refined);
        }
    } else if trace {
        eprintln!(
            "  [trim-refine] lead: no outside samples (first uv2 ({:.6},{:.6}))",
            samples[0].u2, samples[0].v2
        );
    }
    trimmed.extend_from_slice(&samples[start..end]);
    if end < samples.len() {
        let refined = refine(&samples[end], &samples[end - 1]);
        if trace {
            eprintln!(
                "  [trim-refine] tail: cut {} sample(s), refine {}",
                samples.len() - end,
                if refined.is_some() { "ok" } else { "DECLINED" }
            );
        }
        if let Some(refined) = refined {
            trimmed.push(refined);
        }
    } else if trace {
        eprintln!(
            "  [trim-refine] tail: no outside samples (last uv2 ({:.6},{:.6}))",
            samples[samples.len() - 1].u2,
            samples[samples.len() - 1].v2
        );
    }
    trimmed
}

/// `sample` with each bounded coordinate past its window by less than the
/// tolerance, in space, on the window's bound.
fn on_window_edge(
    sample: &MarchSample,
    windows: &Windows<'_>,
    tolerance: &Tolerance,
) -> MarchSample {
    let (surface1, surface2) = windows.surfaces;
    let [u1, v1, u2, v2] = windows.ranges;
    let (windows1, windows2, periodic) = ([u1, v1], [u2, v2], windows.free);
    let mut at = sample.clone();
    let onto =
        |surface: &SurfaceGeometry, uv: (f64, f64), windows: [(f64, f64); 2], free: [bool; 2]| {
            let bound =
                |x: f64, (lo, hi): (f64, f64), free: bool| if free { x } else { x.clamp(lo, hi) };
            let on = (
                bound(uv.0, windows[0], free[0]),
                bound(uv.1, windows[1], free[1]),
            );
            let near = |u: f64, v: f64| {
                tolerance.within_linear(surface.point_at(u, v).distance_to(&sample.point))
            };
            // Each coordinate by itself: past a corner one may ride its bound
            // while the other has left.
            (
                if on.0 != uv.0 && near(on.0, uv.1) {
                    on.0
                } else {
                    uv.0
                },
                if on.1 != uv.1 && near(uv.0, on.1) {
                    on.1
                } else {
                    uv.1
                },
            )
        };
    (at.u1, at.v1) = onto(
        surface1,
        (at.u1, at.v1),
        windows1,
        [periodic[0], periodic[1]],
    );
    (at.u2, at.v2) = onto(
        surface2,
        (at.u2, at.v2),
        windows2,
        [periodic[2], periodic[3]],
    );
    at
}

/// Refine the exact intersection∩window-boundary point between a
/// straddling (outside, inside) sample pair. Each violated non-periodic
/// chart coordinate is pinned at its bound in turn (a corner exit
/// violates two), and of the crossings inside every other window the
/// farthest along is the exit: the other bound was ridden, not crossed.
/// Returns `None` when no solve converges between the pair (a
/// different intersection branch is worse than the unrefined trim), or
/// when the crossing duplicates the inside sample.
fn refine_window_crossing(
    outside_sample: &MarchSample,
    inside_sample: &MarchSample,
    windows: &Windows<'_>,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    let (surface1, surface2) = windows.surfaces;
    let [u1_range, v1_range, u2_range, v2_range] = windows.ranges;
    let free = windows.free;
    let coords = [
        (outside_sample.u1, u1_range, free[0], true, true),
        (outside_sample.v1, v1_range, free[1], true, false),
        (outside_sample.u2, u2_range, free[2], false, true),
        (outside_sample.v2, v2_range, free[3], false, false),
    ];
    let pins = coords
        .iter()
        .filter_map(|&(x, range, is_periodic, on_surface_one, axis_u)| {
            if is_periodic || (range.0..=range.1).contains(&x) {
                return None;
            }
            Some(BoundaryPin {
                on_surface_one,
                axis_u,
                value: x.clamp(range.0, range.1),
            })
        });
    let refined = pins
        .filter_map(|pin| {
            let refined = crossing_at((outside_sample, inside_sample), windows, pin, tolerance)?;
            let refined = on_window_edge(&refined, windows, tolerance);
            if windows.outside(&refined) {
                return None;
            }
            let dist = refined.point.distance_to(&inside_sample.point);
            Some((dist, refined))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0));
    let (dist, refined) = refined?;
    // A duplicate of the inside sample would produce a zero chord in
    // the chord-length parameterization downstream.
    if dist < 1e-12 {
        return None;
    }
    // Wrap chart-periodic coordinates back into the window: the pin
    // constrains ONE coordinate, and the Newton solve may express a
    // free periodic coordinate on the continuation branch just past
    // the seam (measured: a corner crossing at a helical wall's rim ×
    // seam refined to u = −2e-4; without the wrap the sample run
    // carried no seam jump, the period splitter never cut the record
    // at the seam, and the overhanging sliver stranded the assembly —
    // PK-443). Wrapping restores the jump the splitter keys on.
    // By the chart's period: by a window's width, a crossing a hair before
    // the start of a window under a period went to its far end.
    let mut refined = refined;
    let [(pu1, pv1), (pu2, pv2)] = march_periods(surface1, surface2);
    refined.u1 = wrap_parameter(refined.u1, u1_range, pu1);
    refined.v1 = wrap_parameter(refined.v1, v1_range, pv1);
    refined.u2 = wrap_parameter(refined.u2, u2_range, pu2);
    refined.v2 = wrap_parameter(refined.v2, v2_range, pv2);
    Some(refined)
}

/// Where the curve between `outside` and `inside` meets the bound `pin`,
/// before it is known to be in the other windows. The solve holds the bound
/// and nothing else: on a curve that dips over it and back between a few
/// samples it slid from one crossing to the other, and both ends of the
/// stretch were cut at one point (two bent tubes, corpus RR-V 10099083). A root that
/// does not stand between the two samples is not theirs, and the stretch is
/// halved, keeping the half that changes sides, until one does.
fn crossing_at(
    (outside, inside): (&MarchSample, &MarchSample),
    windows: &Windows<'_>,
    pin: BoundaryPin,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    let of = |s: &MarchSample| match (pin.on_surface_one, pin.axis_u) {
        (true, true) => s.u1,
        (true, false) => s.v1,
        (false, true) => s.u2,
        (false, false) => s.v2,
    };
    // Which side of the bound the curve comes from.
    let past = of(outside) > pin.value;
    let (mut b, mut a) = (outside.clone(), inside.clone());
    for _ in 0..HALVINGS {
        // The solve starts where the pinned coordinate meets its bound on
        // the way between the two samples; a coordinate that jumps a period
        // between them starts from the inside one's.
        let (from, to) = (of(&a), of(&b));
        let part = ((pin.value - from) / (to - from)).clamp(0.0, 1.0);
        let s = windows.on_the_way(&a, &b, part);
        let found = newton_boundary_crossing(
            windows.surfaces.0,
            s.u1,
            s.v1,
            windows.surfaces.1,
            s.u2,
            s.v2,
            pin,
            tolerance,
        );
        if let Some(found) = found.filter(|f| stands_between(f, &a, &b, tolerance)) {
            return Some(found);
        }
        if tolerance.within_linear(a.point.distance_to(&b.point)) {
            return None;
        }
        let middle = windows.between(&a, &b, 0.5, tolerance)?;
        if (of(&middle) > pin.value) == past && of(&middle) != pin.value {
            b = middle;
        } else {
            a = middle;
        }
    }
    None
}

#[cfg(test)]
#[path = "surface_surface_trim_tests.rs"]
mod tests;
