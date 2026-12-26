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
    let outside = |s: &MarchSample| {
        let out =
            |x: f64, range: (f64, f64), periodic: bool| !periodic && (x < range.0 || x > range.1);
        out(s.u1, u1_range, periodic_u1)
            || out(s.v1, v1_range, periodic_v1)
            || out(s.u2, u2_range, periodic_u2)
            || out(s.v2, v2_range, periodic_v2)
    };
    // A curve running along a window's edge strays over it by rounding, and
    // is on it: read as outside, its samples were trimmed as far as the next
    // that happened to round inwards, 0.1 short of the face's corner (XK-V
    // 13764, the wall of a block under a domed cap).
    let samples: Vec<MarchSample> = samples
        .iter()
        .map(|s| {
            on_window_edge(
                s,
                (surface1, [u1_range, v1_range]),
                (surface2, [u2_range, v2_range]),
                [periodic_u1, periodic_v1, periodic_u2, periodic_v2],
                tolerance,
            )
        })
        .collect();
    let Some(start) = samples.iter().position(|s| !outside(s)) else {
        return Vec::new();
    };
    let end = samples.len() - samples.iter().rev().position(|s| !outside(s)).unwrap_or(0);

    let refine = |outside_sample: &MarchSample, inside_sample: &MarchSample| {
        refine_window_crossing(
            outside_sample,
            inside_sample,
            surface1,
            u1_range,
            v1_range,
            surface2,
            u2_range,
            v2_range,
            (periodic_u1, periodic_v1, periodic_u2, periodic_v2),
            tolerance,
        )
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
    (surface1, windows1): (&SurfaceGeometry, [(f64, f64); 2]),
    (surface2, windows2): (&SurfaceGeometry, [(f64, f64); 2]),
    periodic: [bool; 4],
    tolerance: &Tolerance,
) -> MarchSample {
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
/// Returns `None` when no solve converges within the straddling gap (a
/// different intersection branch is worse than the unrefined trim), or
/// when the crossing duplicates the inside sample.
#[allow(clippy::too_many_arguments)]
fn refine_window_crossing(
    outside_sample: &MarchSample,
    inside_sample: &MarchSample,
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    periodic: (bool, bool, bool, bool),
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    let coords = [
        (outside_sample.u1, u1_range, periodic.0, true, true),
        (outside_sample.v1, v1_range, periodic.1, true, false),
        (outside_sample.u2, u2_range, periodic.2, false, true),
        (outside_sample.v2, v2_range, periodic.3, false, false),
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
    let windows = [u1_range, v1_range, u2_range, v2_range];
    let free = [periodic.0, periodic.1, periodic.2, periodic.3];
    let gap = outside_sample.point.distance_to(&inside_sample.point);
    let refined = pins
        .filter_map(|pin| {
            let refined = crossing_at(
                (outside_sample, inside_sample),
                (surface1, surface2),
                (windows, free),
                pin,
                tolerance,
            )?;
            let refined = on_window_edge(
                &refined,
                (surface1, [u1_range, v1_range]),
                (surface2, [u2_range, v2_range]),
                free,
                tolerance,
            );
            let at = [refined.u1, refined.v1, refined.u2, refined.v2];
            let inside = (0..4).all(|k| free[k] || (windows[k].0..=windows[k].1).contains(&at[k]));
            let dist = refined.point.distance_to(&inside_sample.point);
            (inside && dist <= gap * 4.0 + tolerance.linear()).then_some((dist, refined))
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
/// before it is known to be in the other windows.
fn crossing_at(
    (b, a): (&MarchSample, &MarchSample),
    (surface1, surface2): (&SurfaceGeometry, &SurfaceGeometry),
    (windows, free): ([(f64, f64); 4], [bool; 4]),
    pin: BoundaryPin,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    // The solve starts where the pinned coordinate meets its bound on the
    // way between the two samples, a march step apart; a coordinate that
    // jumps a period between them starts from the inside one's.
    let of = |s: &MarchSample| match (pin.on_surface_one, pin.axis_u) {
        (true, true) => s.u1,
        (true, false) => s.v1,
        (false, true) => s.u2,
        (false, false) => s.v2,
    };
    let (from, to) = (of(a), of(b));
    let part = ((pin.value - from) / (to - from)).clamp(0.0, 1.0);
    let between = |inside: f64, outside: f64, k: usize| {
        let range = windows[k];
        let jumps = free[k] && (outside - inside).abs() > 0.5 * (range.1 - range.0);
        if jumps {
            inside
        } else {
            inside + (outside - inside) * part
        }
    };
    newton_boundary_crossing(
        surface1,
        between(a.u1, b.u1, 0),
        between(a.v1, b.v1, 1),
        surface2,
        between(a.u2, b.u2, 2),
        between(a.v2, b.v2, 3),
        pin,
        tolerance,
    )
}

#[cfg(test)]
#[path = "surface_surface_trim_tests.rs"]
mod tests;
