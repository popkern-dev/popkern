//! Differential marching for surface-surface intersection curves.

#[path = "marching_helpers.rs"]
mod marching_helpers;
#[path = "marching_linalg.rs"]
mod marching_linalg;
#[path = "marching_newton.rs"]
pub mod marching_newton;
use marching_helpers::{
    arrival_alignment, bounded_window, closing_sample, distance_over_step, exits_window,
    has_gone_round, principal_branch_seed,
};

pub(crate) use marching_newton::march_project;
pub use marching_newton::{BoundaryPin, refine_boundary_crossing};

use crate::geometry::Point3;
use crate::geometry::curve_account::CurveStop;
use crate::geometry::intersection::adaptive_step::curve_curvature;
#[cfg(test)]
use crate::geometry::intersection::degeneracy::DegeneracyHandler;
use crate::geometry::intersection::surface_surface_consumed::consumed_reach;
use crate::geometry::intersection::surface_surface_typed::SurfaceWindow;
#[cfg(test)]
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

#[path = "marching_types.rs"]
mod marching_types;
pub use marching_types::{BranchPoint, MarchSample};
pub(crate) use marching_types::{MarchEnd, Marched};

#[path = "marching_crossing.rs"]
mod marching_crossing;
#[path = "marching_crossing_contact.rs"]
mod marching_crossing_contact;
use marching_crossing_contact::normals_sine;
#[path = "marching_direction.rs"]
mod marching_direction;
#[path = "marching_rules.rs"]
pub(crate) mod marching_rules;
#[path = "marching_touch.rs"]
mod marching_touch;
use marching_direction::{Ahead, BLIND, OVER_A_ROW, STEPS_ACROSS_FACES, faces_size};
use marching_rules::{Holds, Rules, Until};
#[path = "marching_crossing_departures.rs"]
mod marching_crossing_departures;
#[path = "marching_crossing_ring.rs"]
mod marching_crossing_ring;
#[path = "marching_crossing_round.rs"]
mod marching_crossing_round;
pub(crate) use marching_crossing_departures::{cut_within_zone, departures_at_ends};
#[path = "marching_rebranch.rs"]
pub(crate) mod marching_rebranch;
pub(crate) use marching_helpers::{window_covers_period, wrap_parameter};
pub(crate) use marching_rebranch::march_periods;
pub(crate) use marching_rebranch::rebranch_sample_pub;
#[path = "marching_span.rs"]
pub(crate) mod marching_span;
use marching_span::{Heading, first_step, step_across_windows};
#[path = "marching_step.rs"]
pub(crate) mod marching_step;

#[path = "marching_settle.rs"]
pub(crate) mod marching_settle;
#[path = "marching_space.rs"]
pub(crate) mod marching_space;
use marching_step::{Stepper, on_windows};

/// [`follow`] along a crossing, until it closes.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn march_one_direction(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    start: &MarchSample,
    direction_sign: f64,
    tolerance: &Tolerance,
    handler: &dyn DegeneracyHandler,
) -> (Vec<MarchSample>, MarchEnd) {
    follow(
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
        (start, direction_sign),
        tolerance,
        &Rules::crossing(handler),
    )
}

/// Follow a curve of the two surfaces one way from `start`: its samples, and
/// how it ended (`MarchEnd`). The one marcher; what its curve holds to and
/// where it ends are the caller's `rules`.
pub(crate) fn follow(
    (surface1, (u1_range, v1_range)): SurfaceWindow<'_>,
    (surface2, (u2_range, v2_range)): SurfaceWindow<'_>,
    (start, direction_sign): (&MarchSample, f64),
    tolerance: &Tolerance,
    rules: &Rules<'_>,
) -> (Vec<MarchSample>, MarchEnd) {
    // Every ending names itself; a trace this long is no curve.
    let max_steps = 100_000;
    let linear = tolerance.linear();
    let surfaces = (surface1, surface2);
    let windows = [u1_range, v1_range, u2_range, v2_range];
    let periods = march_periods(surface1, surface2);
    let [(period_u1, period_v1), (period_u2, period_v2)] = periods;
    let axes = [period_u1, period_v1, period_u2, period_v2];
    // Steps are lengths of the faces followed over: no step is longer than a
    // part of them, and one taken blind, where the surfaces say no way, is
    // a small part.
    let faces = faces_size(
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
    )
    .min(rules.until.farthest(&start.point));
    let (widest, blind) = (faces / STEPS_ACROSS_FACES, faces * BLIND);
    let mut stepper = Stepper {
        surfaces,
        holds: rules.holds,
        windows,
        bounded: std::array::from_fn(|k| bounded_window(windows[k], axes[k])),
        periods,
        tolerance,
        sign: direction_sign,
        over_row: faces * OVER_A_ROW,
        phantoms: 0,
        phantom_cache: Vec::new(),
    };
    // A step is as long as the smooth curve through the samples allows
    // (`marching_span`), the first as the curve's bend at the start says.
    let mut facing = rules.holds.heading(surfaces, start, (direction_sign, None));
    let across = |h: &Heading| {
        let most = step_across_windows(h, windows);
        most.min(widest)
    };
    let mut step_size = facing
        .and_then(|h| {
            let bend = curve_curvature(
                (surface1, (start.u1, start.v1)),
                (surface2, (start.u2, start.v2)),
            )?;
            Some(first_step(bend, linear, across(&h)))
        })
        .unwrap_or(blind);
    // A trace passing its start this near has closed on it.
    let closing = match rules.holds {
        Holds::Crossing => consumed_reach(10.0 * linear, surfaces, start, tolerance),
        // Solved to rounding however flat the touch.
        Holds::Touching { .. } => 10.0 * linear,
    };

    let mut samples = vec![start.clone()];
    let mut termination = MarchEnd::Stopped(CurveStop::StepBudget); // breaks overwrite
    // ORBIT GUARD state (see the near-return check after the strict closure
    // test): arc so far, at the last near-return (the start, whose departure
    // is no return; scene 119), and the near-returns.
    let mut arc_acc = 0.0_f64;
    let mut last_near_arc = 0.0_f64;
    let mut near_returns = 0u32;
    let mut stalls = 0u32; // STALL GUARD run length
    // A tangent crossing ends the trace (`marching_crossing`), looked for up
    // to a step ahead: its unit is a quarter of one.
    let crossing = marching_crossing::Crossing::new(
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
        tolerance,
    );

    'march: for _ in 0..max_steps {
        let current = &samples[samples.len() - 1];

        let ahead = Ahead {
            surfaces,
            rules,
            tolerance,
            sign: direction_sign,
            blind,
        };
        let (t_normalized, taken) = match ahead.direction(current, facing, step_size) {
            Ok(found) => found,
            Err(stop) => {
                termination = MarchEnd::Stopped(stop);
                break;
            }
        };
        step_size = taken;

        // The step, shorter until the curve laid over it holds.
        let Some(step) = stepper.take((current, facing), &t_normalized, step_size) else {
            termination = match rules.holds {
                Holds::Touching { .. } => MarchEnd::Stopped(CurveStop::Parted),
                // Newton gives out at a tangent crossing: the trace ends
                // there.
                Holds::Crossing
                    if crossing.rescue(&mut samples, t_normalized, 0.25 * step_size) =>
                {
                    MarchEnd::Node
                }
                Holds::Crossing => MarchEnd::Stopped(CurveStop::NoStepSolves),
            };
            if termination != MarchEnd::Node {
                trace_march_exhaustion(surface1, surface2, samples.last());
            }
            break;
        };
        let length = step.length;
        let mut sample = step.sample;
        // Where the trace passes nearest its start, and the place it is to
        // end at, along the curve laid over the step.
        let passes = |p: &Point3| {
            let (from, to) = ((current, facing), (&step.reached, step.heading));
            distance_over_step(surfaces, from, to, p)
        };
        let to_start = passes(&start.point);
        let arrived = match rules.until {
            Until::Round => false,
            Until::At { place, within } => passes(&place) <= closing.max(within),
        };

        // Wrap periodic parameters before the domain check, closed NURBS
        // charts too (their seam bounds only the chart;
        // `geometry::chart_periods`).
        let by_surface = [(u1_range, v1_range), (u2_range, v2_range)];
        sample = on_windows(surfaces, by_surface, periods, sample, (rules.holds, linear));
        let onward = step.heading.map(|h| h.along);
        let way = (direction_sign, onward.as_ref());
        facing = rules.holds.heading(surfaces, &sample, way);
        step_size = facing.map_or(blind, |h| step.next.min(across(&h)));
        if let (Until::At { place, .. }, true) = (rules.until, arrived) {
            let along = facing.map_or(t_normalized, |h| h.along);
            let there = rules
                .holds
                .solve(surfaces, &sample, (&place, &along), tolerance);
            samples.push(there.unwrap_or(sample));
            return ended(samples, MarchEnd::Arrived);
        }
        if rules.until.is_lost(&start.point, &sample.point) {
            return ended(samples, MarchEnd::Left);
        }

        // Check domain bounds on every axis the window bounds: non-periodic
        // axes and sub-period windows of periodic ones (see `exits_window`).
        let at = marching_span::coordinates(&sample);
        let exits: [bool; 4] = std::array::from_fn(|k| exits_window(at[k], windows[k], axes[k]));
        if exits.contains(&true) {
            trace_march_exit(&sample, exits, windows);
            // The exiting sample IS emitted: window trimming downstream
            // refines the exact boundary crossing from the straddling pair,
            // and discarding it left the trace up to one step short of the
            // window (a blade-girdle record ended 9.1e-5 shy of its
            // span-boundary junction, the open-chain weld bridged the gap,
            // and the welded tail bent 3.3e-5 off the span surface, PK-443).
            samples.push(sample);
            return ended(samples, MarchEnd::Left);
        }

        let prev_point = current.point;
        arc_acc += sample.point.distance_to(&prev_point);
        let alignment = arrival_alignment(&samples, prev_point, sample.point);

        // Closure: the curve over this step passes the start as near as two
        // traces of one curve stand, travelling the start's way, after an
        // arc its ends could not be that near without turning back. A ball
        // of a step and a half round the start closed a thin loop's far
        // branch on it (375) and a small loop a third round (1043). The
        // trace ends on its start. A loop closing through a tangent crossing
        // ends at it, as its march back from the departure did (1060: 4.8e-5
        // short, the record dangled). A lens a few tolerances deep is shorter
        // round than that arc, and closes once it has gone round.
        let returned =
            |within: f64, since: f64| to_start <= within && arc_acc - since > 16.0 * within;
        let round = returned(closing, 0.0)
            || to_start <= closing && has_gone_round(&samples, sample.point, closing);
        if round && alignment > 0.0 && samples.len() > 1 {
            samples.push(closing_sample(start, &sample, windows, axes));
            if rules.holds == Holds::Crossing
                && crossing.closes_at_crossing(&mut samples, 0.25 * length)
            {
                termination = MarchEnd::Node;
                break 'march;
            }
            return ended(samples, MarchEnd::Closed);
        }

        // ORBIT GUARD: a trace returning NEAR its start without closing on
        // it goes round the same ring again, a numerical orbit and no new
        // geometry (a near-tangent ring of a conic cube corner went round
        // 400 times, 41 GB of samples, PK-460). Two near returns a lap apart
        // end it; downstream has a trace of two laps. It counts only in the
        // start's own direction: a deep-grind plane cuts a coil tube in one
        // S-shaped trace whose far arc passes the start the other way.
        let near_band = 16.0 * closing;
        if returned(near_band, last_near_arc) && alignment > 0.9 && samples.len() > 1 {
            last_near_arc = arc_acc;
            near_returns += 1;
            if near_returns >= 2 {
                samples.push(sample);
                return ended(samples, MarchEnd::Stopped(CurveStop::Orbits));
            }
        }

        // Back on the sample before last: turned round at a tangency.
        if marching_helpers::turns_back(&samples, sample.point, length) {
            return ended(samples, MarchEnd::Stopped(CurveStop::TurnsBack));
        }
        // STALL GUARD: steps each advancing under 1% of the step asked for
        // are a point, not a curve (a 70 um Gregory cap's corner contact
        // ground 200k steps per trace).
        let stalled = sample.point.distance_to(&prev_point) < 0.01 * length;
        stalls = if stalled { stalls + 1 } else { 0 };
        if stalls >= 64 {
            samples.push(sample);
            return ended(samples, MarchEnd::Stopped(CurveStop::NoProgress));
        }
        match rules.holds {
            Holds::Touching { .. } => samples.push(sample),
            Holds::Crossing => {
                let met = crossing.push(&mut samples, sample, t_normalized, 0.25 * length);
                if let Some(end) = met {
                    return ended(samples, end);
                }
            }
        }
    }
    ended(samples, termination)
}

/// A directional trace and how it ended, traced.
fn ended(samples: Vec<MarchSample>, end: MarchEnd) -> (Vec<MarchSample>, MarchEnd) {
    trace_march_termination(end, &samples);
    (samples, end)
}

#[path = "marching_bidirectional.rs"]
mod marching_bidirectional;
#[cfg(test)]
pub(crate) use marching_bidirectional::march;
pub(crate) use marching_bidirectional::{march_both_ways, seed_on_curve};
use marching_bidirectional::{trace_march_exhaustion, trace_march_exit, trace_march_termination};

#[cfg(test)]
#[path = "marching_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "marching_tests_coverage.rs"]
mod coverage_tests;

#[cfg(test)]
#[path = "marching_tests_torus.rs"]
mod torus_tests;
