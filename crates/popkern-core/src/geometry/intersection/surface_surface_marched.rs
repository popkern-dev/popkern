//! Following the curves of two surfaces from their seeds.

use super::surface_surface_fitting::{Followed, fit_marched_trace};
use super::surface_surface_overlap_seed::push_rescue_seeds;
use super::surface_surface_tangential::tangential_crossing_certificate;
use super::surface_surface_trace::trace_ssi_seed;
use super::surface_surface_trim::trim_to_windows;
use super::{SurfaceSurfaceIntersection, SurfaceWindow};
use crate::error::CoreError;
use crate::geometry::curve_account::CurveEnd;
use crate::geometry::intersection::degeneracy::DegeneracyHandler;
use crate::geometry::intersection::marching::marching_rules::{Holds, Rules};
use crate::geometry::intersection::marching::marching_step::on_windows;
use crate::geometry::intersection::marching::{
    MarchEnd, MarchSample, cut_within_zone, departures_at_ends, march_both_ways, march_periods,
    seed_on_curve,
};
use crate::geometry::intersection::starting_points::find_branch_points;
use crate::geometry::intersection::surface_surface_consumed::{
    ConsumedTrace, consume_march, consumed_reach, point_near_traces,
};
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// The most curves one pair of surfaces may meet in. A corrugated sheet
/// crosses a plane once a ridge, so the limit is well past any drawn part;
/// a pair past it is declined, never cut short.
const MOST_CURVES: usize = 4096;

/// How the ends of `samples` stopped, where they are what the windows left
/// of the `whole` trace, whose own ends stopped as `ends` say. A loop set out
/// on from outside the windows is an arc once they have cut it: called closed
/// all the same, one across a face's edge was bent shut through the outside,
/// 8e-5 off both surfaces (corpus WG-E 12706).
fn followed_ends(
    whole: &[MarchSample],
    samples: &[MarchSample],
    ends: [MarchEnd; 2],
    tolerance: &Tolerance,
) -> Followed {
    let meet = samples
        .first()
        .zip(samples.last())
        .is_some_and(|(a, b)| tolerance.within_linear(a.point.distance_to(&b.point)));
    let is_closed = ends == [MarchEnd::Closed; 2] && meet;
    let same = |a: Option<&MarchSample>, b: Option<&MarchSample>| {
        a.zip(b)
            .is_some_and(|(a, b)| a.point.distance_to(&b.point) == 0.0)
    };
    let own = [
        same(whole.first(), samples.first()),
        same(whole.last(), samples.last()),
    ];
    let end = |k: usize| match ends[k] {
        MarchEnd::Closed if is_closed => CurveEnd::Closed,
        _ if !own[k] => CurveEnd::SurfaceEdge,
        MarchEnd::Left | MarchEnd::Closed => CurveEnd::SurfaceEdge,
        MarchEnd::Arrived => CurveEnd::Trimmed,
        MarchEnd::Node | MarchEnd::Touch => CurveEnd::TangentPoint,
        MarchEnd::Stopped(why) => CurveEnd::Stopped(why),
    };
    Followed {
        is_closed,
        ends: [end(0), end(1)],
    }
}

/// `padded`, the entry band about a window of `surface`'s rows, short of a
/// cone's tip. Past the tip lies the cone's other half: followed from there,
/// a curve ran over the tip onto the half asked for, and one loop came back
/// three times (CR-V 10097067).
fn short_of_tip(surface: &SurfaceGeometry, window: (f64, f64), padded: (f64, f64)) -> (f64, f64) {
    match surface {
        SurfaceGeometry::Cone { .. } if window.0 >= 0.0 => (padded.0.max(0.0), padded.1),
        SurfaceGeometry::Cone { .. }
        | SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Sphere { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => padded,
    }
}

/// Follow every seed of `branch_queue` no curve found yet runs through, and
/// put the curves into `results`. Branches met on the way join the queue.
pub(super) fn march_seeds(
    (surface1, (u1_range, v1_range)): SurfaceWindow<'_>,
    (surface2, (u2_range, v2_range)): SurfaceWindow<'_>,
    mut branch_queue: Vec<(MarchSample, bool)>,
    (tolerance, handler): (&Tolerance, &dyn DegeneracyHandler),
    results: &mut Vec<SurfaceSurfaceIntersection>,
) -> Result<(), CoreError> {
    // Traced polylines, tested by SEGMENT (point proximity re-marched one
    // cylinder x NURBS arc 18-20 times), each seed at `consumed_reach`.
    let mut consumed: Vec<ConsumedTrace> = Vec::new();
    let consumed_radius = tolerance.linear() * 10.0;

    // March windows: non-periodic ranges padded by 1% of extent. A seed
    // may converge just outside the window, and the domain-exit check
    // killed its trace at step one (a pyramid4 strip x cap seed 2.5e-3
    // outside the cap's knot window). The pad widens march termination
    // only; seeding, coincidence and reported ranges keep the caller's
    // windows, and trim classification clips curve extent.
    let pad_window = |range: (f64, f64), periodic: bool| {
        if periodic {
            range
        } else {
            let entry_band = 0.01 * (range.1 - range.0);
            (range.0 - entry_band, range.1 + entry_band)
        }
    };
    // Periodicity here includes geometrically-closed NURBS charts —
    // the march wraps their seam instead of terminating on it (see
    // `geometry::chart_periods`).
    let (periodic_u1, periodic_v1) = crate::geometry::chart::ChartDescriptor::closed_of(surface1);
    let (periodic_u2, periodic_v2) = crate::geometry::chart::ChartDescriptor::closed_of(surface2);
    let march_u1 = pad_window(u1_range, periodic_u1);
    let march_v1 = short_of_tip(surface1, v1_range, pad_window(v1_range, periodic_v1));
    let march_u2 = pad_window(u2_range, periodic_u2);
    let march_v2 = short_of_tip(surface2, v2_range, pad_window(v2_range, periodic_v2));

    // RESCUE rungs when seeding-and-marching emits nothing: exact
    // implicit-distance sign changes on a knot-span grid (a phantom basin
    // can swallow every midpoint solve, surface_surface_implicit_seed),
    // then the loops round overlaps (surface_surface_overlap_seed).
    let mut rescues = 0;
    // The halves leaving tangent crossings, before the other seeds.
    let mut leaving: Vec<(MarchSample, bool)> = Vec::new();
    'rescue: loop {
        while let Some(((seed, demoted), leaves)) =
            (leaving.pop().map(|s| (s, true))).or_else(|| branch_queue.pop().map(|s| (s, false)))
        {
            // The queue empties because a followed seed is consumed; two
            // surfaces met in more curves than this are not read right.
            if results.len() > MOST_CURVES {
                return Err(CoreError::TooManyIntersectionCurves { limit: MOST_CURVES });
            }

            // A seed stands within the tolerance of both surfaces, which at
            // a shallow angle leaves it far beside their curve: a lens three
            // tolerances deep was followed 51 times. Compared with the curves
            // found as it lies on its own.
            let seed = seed_on_curve((surface1, surface2), &seed, Holds::Crossing, tolerance)
                .unwrap_or(seed);
            // Past the seam of a clamped closed chart its point is of the
            // last span run on, off the surface: compared so, it lay on no
            // curve, and a tube cut across was followed 221 times.
            let seed = on_windows(
                (surface1, surface2),
                [(march_u1, march_v1), (march_u2, march_v2)],
                march_periods(surface1, surface2),
                seed,
                (Holds::Crossing, tolerance.linear()),
            );
            // A half's seed stands past its crossing's zone, which beside a
            // face's edge is past the entry band too: held to the band, one
            // 1e-4 of the face over it was dropped, and the crossing kept
            // three of its four halves (corpus PW-V 10437).
            let around = |band: (f64, f64), window: (f64, f64), at: f64| {
                let past = 0.01 * (window.1 - window.0);
                match leaves && band != window {
                    true => (band.0.min(at - past), band.1.max(at + past)),
                    false => band,
                }
            };
            // Skip if already traced through this region.
            let reach = consumed_reach(consumed_radius, (surface1, surface2), &seed, tolerance);
            if point_near_traces(&seed.point, &consumed, reach) {
                trace_ssi_seed(true, &seed.point, demoted, reach, consumed.len());
                continue;
            }
            trace_ssi_seed(false, &seed.point, demoted, reach, consumed.len());

            let followed = march_both_ways(
                surface1,
                around(march_u1, u1_range, seed.u1),
                around(march_v1, v1_range, seed.v1),
                surface2,
                around(march_u2, u2_range, seed.u2),
                around(march_v2, v2_range, seed.v2),
                &seed,
                tolerance,
                &Rules::crossing(handler),
            );
            let (samples, is_closed) = (followed.samples, followed.is_closed);

            // For EMITTING traces, consumption covers the FULL trace, not
            // the emitted span: seeds converge unclamped and legitimately
            // land on curve stretches beyond the caller's windows (the
            // march windows are padded), and consuming only the trimmed
            // polyline re-marched the identical curve once per
            // out-of-window seed — a thread-groove flank × shank pair
            // re-traced its 28-unit helix 19 times and flooded
            // consolidation with duplicate records (PK-460). Scoped to
            // emitting traces only: a trace TRIMMED TO NOTHING or a
            // failed-certificate blob keeps its tuned consumption (the
            // grazing strip×cap pin measured that full consumption there
            // starves the honest re-seeds — tangent-chart uv registration
            // is sloppy enough that a blob's samples can all read
            // out-of-window while later seeds trace the real crossing).
            let full_trace =
                ConsumedTrace::through((surface1, surface2), &samples, is_closed, tolerance);

            // The entry band exists so an out-of-window seed can walk into
            // the caller's windows — it must not widen the EMITTED curve:
            // callers key curve endpoints against their own trim windows
            // (measured: 1% overhang declined the variable-radius setback
            // serve). Trim leading/trailing samples outside the caller's
            // windows, refining each trimmed end onto the exact window
            // boundary — mechanism and measured rationale in
            // `surface_surface_trim`.
            let whole = samples;
            let samples = trim_to_windows(
                &whole, surface1, u1_range, v1_range, surface2, u2_range, v2_range, tolerance,
            );

            if samples.len() < 2 {
                continue; // too few samples to fit
            }
            // An arm from a touch to a window's edge the zone reaches over.
            let ends = followed_ends(&whole, &samples, followed.ends, tolerance).ends;
            let samples = match ends {
                [CurveEnd::TangentPoint, CurveEnd::SurfaceEdge]
                | [CurveEnd::SurfaceEdge, CurveEnd::TangentPoint] => cut_within_zone(
                    samples,
                    ends[1] == CurveEnd::TangentPoint,
                    (surface1, (march_u1, march_v1)),
                    (surface2, (march_u2, march_v2)),
                    tolerance,
                ),
                _ => samples,
            };
            // A demoted-tangent trace must certify an actual CROSSING
            // before emission: probes offset to either side of the traced
            // curve must flip the sign of the analytic operand's implicit
            // distance. Near-contact blobs (surfaces within tolerance
            // around a touch, no sign change) and pairs with no analytic
            // side to certify against stay on the tangency-silent
            // contract.
            if demoted
                && !tangential_crossing_certificate(
                    surface1, surface2, &samples, is_closed, tolerance,
                )
            {
                // The trace is a near-contact blob, not a crossing — but it
                // IS the answer for every other seed lying on it. Mark it
                // consumed so the remaining seeds of a tangent band do not
                // each repeat the identical full-cap march (measured: ~2100
                // seeds × 20 001 steps on a fillet strip × corner sphere
                // pair before the analytic arm covered that class, PK-390).
                // Trimmed span only — see the scoping note on
                // `full_trace` above.
                consumed.push(ConsumedTrace::through(
                    (surface1, surface2),
                    &samples,
                    false,
                    tolerance,
                ));
                continue;
            }

            // Mark the traced polyline as consumed (full trace — see above).
            // A closed trace consumes as a RING: the closure gap the
            // step loop never walked is claimed at the gap's own
            // radius (PK-484 — see `ConsumedTrace`).
            consume_march(
                &mut consumed,
                &seed,
                full_trace,
                (surface1, surface2),
                (reach, tolerance),
            );

            // 4. Segment at UV period jumps, weld marched closure, fit
            //    (PK-304) — mechanism and measured rationale in
            //    `surface_surface_fitting::fit_marched_trace`.
            fit_marched_trace(
                &samples,
                followed_ends(&whole, &samples, followed.ends, tolerance),
                (surface1, surface2),
                tolerance,
                results,
            )?;

            // 5. Branches near this seed, and those leaving a tangent
            //    crossing the trace ends at.
            let new_branches = find_branch_points(
                surface1, u1_range, v1_range, surface2, u2_range, v2_range, &samples, &seed,
                tolerance,
            );
            let windows = (
                (surface1, (march_u1, march_v1)),
                (surface2, (march_u2, march_v2)),
            );
            let halves = departures_at_ends(&samples, windows.0, windows.1, tolerance);
            let untraced = |branch: &MarchSample| {
                let reach =
                    consumed_reach(consumed_radius, (surface1, surface2), branch, tolerance);
                !point_near_traces(&branch.point, &consumed, reach)
            };
            let queued = |seeds: Vec<MarchSample>| {
                let new = seeds.into_iter().filter(untraced);
                new.map(|s| (s, demoted)).collect::<Vec<_>>()
            };
            branch_queue.extend(queued(new_branches));
            leaving.extend(queued(halves));
        }
        let windows = ((u1_range, v1_range), (u2_range, v2_range));
        let pairs = ((surface1, windows.0), (surface2, windows.1));
        if results.is_empty()
            && push_rescue_seeds(&mut rescues, &mut branch_queue, pairs, tolerance)
        {
            continue 'rescue;
        }
        break;
    }
    Ok(())
}

#[cfg(test)]
#[path = "surface_surface_marched_tests.rs"]
mod tests;
