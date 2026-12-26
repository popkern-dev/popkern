//! Differential marching for surface-surface intersection curves.

#[path = "marching_helpers.rs"]
mod marching_helpers;
#[path = "marching_linalg.rs"]
mod marching_linalg;
#[path = "marching_newton.rs"]
pub mod marching_newton;
use marching_helpers::{
    arrival_alignment, bounded_window, closing_sample, distance_over_step, exits_window,
    find_tangent_march_direction, has_gone_round, principal_branch_seed, recover_singular_normal,
};

pub(crate) use marching_newton::march_project;
pub use marching_newton::{BoundaryPin, refine_boundary_crossing};

use crate::geometry::curve_account::CurveStop;
use crate::geometry::intersection::adaptive_step::curve_curvature;
use crate::geometry::intersection::degeneracy::DegeneracyHandler;
use crate::geometry::intersection::surface_surface_consumed::consumed_reach;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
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
#[path = "marching_crossing_departures.rs"]
mod marching_crossing_departures;
#[path = "marching_crossing_ring.rs"]
mod marching_crossing_ring;
pub(crate) use marching_crossing_departures::departures_at_ends;
#[path = "marching_rebranch.rs"]
mod marching_rebranch;
pub(crate) use marching_helpers::{window_covers_period, wrap_parameter};
pub(crate) use marching_rebranch::march_periods;
pub(crate) use marching_rebranch::rebranch_sample_pub;
#[path = "marching_span.rs"]
pub(crate) mod marching_span;
use marching_span::{Heading, first_step, heading, step_across_windows};
#[path = "marching_step.rs"]
mod marching_step;

#[path = "marching_settle.rs"]
pub(crate) mod marching_settle;
#[path = "marching_space.rs"]
pub(crate) mod marching_space;
use marching_step::{Stepper, on_windows};

/// March in one direction along the intersection curve: its samples,
/// and how it ended (`MarchEnd`); `refine` brings each step onto the
/// curve (`marching_newton::settled`).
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
    // Every ending names itself; a trace this long is no curve.
    let max_steps = 100_000;
    let epsilon = tolerance.solver();
    // Chart normals are lengths squared (fixed-resolution.md S2).
    let tuned = crate::tuned_scale();
    let linear = tolerance.linear();
    let surfaces = (surface1, surface2);
    let windows = [u1_range, v1_range, u2_range, v2_range];
    let periods = march_periods(surface1, surface2);
    let [(period_u1, period_v1), (period_u2, period_v2)] = periods;
    let axes = [period_u1, period_v1, period_u2, period_v2];
    let mut stepper = Stepper {
        surfaces,
        windows,
        bounded: std::array::from_fn(|k| bounded_window(windows[k], axes[k])),
        periods,
        tolerance,
        sign: direction_sign,
        phantoms: 0,
        phantom_cache: Vec::new(),
    };
    // A step is as long as the smooth curve through the samples allows
    // (`marching_span`), the first as the curve's bend at the start says.
    let mut facing = heading(surfaces, start, direction_sign);
    let across = |h: &Heading| {
        let most = step_across_windows(h, windows);
        if most.is_finite() { most } else { 1e6 * linear }
    };
    let mut step_size = facing
        .and_then(|h| {
            let bend = curve_curvature(
                (surface1, (start.u1, start.v1)),
                (surface2, (start.u2, start.v2)),
            )?;
            Some(first_step(bend, linear, across(&h)))
        })
        .unwrap_or(50.0 * linear);
    // A trace passing its start this near has closed on it.
    let closing = consumed_reach(10.0 * linear, surfaces, start, tolerance);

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

        // Compute surface normals at current parameters.
        let mut n1 = surface1.normal_at(current.u1, current.v1);
        let mut n2 = surface2.normal_at(current.u2, current.v2);

        // Check singularity: degenerate normal on surface 1.
        if n1.length() < epsilon * tuned {
            if handler.on_singularity(&current.point) {
                termination = MarchEnd::Stopped(CurveStop::NoNormal);
                break;
            }
            // Handler returned false (robust): estimate near the
            // singularity, walking forward with a halving step.
            match recover_singular_normal(surface1, current.u1, current.v1, step_size, tolerance) {
                Some((estimated, reduced)) => {
                    n1 = estimated;
                    step_size = reduced;
                }
                None => {
                    termination = MarchEnd::Stopped(CurveStop::NoNormal);
                    break;
                }
            }
        }

        // Check singularity: degenerate normal on surface 2.
        if n2.length() < epsilon * tuned {
            if handler.on_singularity(&current.point) {
                termination = MarchEnd::Stopped(CurveStop::NoNormal);
                break;
            }
            match recover_singular_normal(surface2, current.u2, current.v2, step_size, tolerance) {
                Some((estimated, reduced)) => {
                    n2 = estimated;
                    step_size = reduced;
                }
                None => {
                    termination = MarchEnd::Stopped(CurveStop::NoNormal);
                    break;
                }
            }
        }

        // Tangent direction = N1 x N2.
        let t_raw = n1.cross(&n2);
        let t_len = t_raw.length();

        // Tangent where the normals' angle has a near-zero sine. Chart
        // normals carry the charts' speeds: at a thousandth scale the
        // bare |N1 x N2| read 3e-13 at a 0.17 crossing and the march
        // stalled at the tolerance step (SW-E 765).
        let t_normalized = if t_len < epsilon * n1.length() * n2.length() {
            let angle = n1.angle_to(&n2);
            if handler.on_tangent_during_march(&current.point, angle) {
                termination = MarchEnd::Stopped(CurveStop::NoDirection);
                break;
            }
            // Handler returned false (robust): use perturbation-based
            // direction, in steps of the tolerance.
            step_size = linear;
            match find_tangent_march_direction(
                surface1,
                current.u1,
                current.v1,
                surface2,
                current.u2,
                current.v2,
                &current.point,
                tolerance,
            ) {
                Some(dir) => dir * direction_sign,
                None => {
                    termination = MarchEnd::Stopped(CurveStop::NoDirection);
                    break;
                }
            }
        } else {
            // By its own length, which the test above holds from zero.
            match crate::resolution::normalized_at(t_raw, 4) {
                Some(t) => t * direction_sign,
                None => {
                    termination = MarchEnd::Stopped(CurveStop::NoDirection);
                    break;
                }
            }
        };

        // The step, shorter until the curve laid over it holds.
        let Some(step) = stepper.take((current, facing), &t_normalized, step_size) else {
            // Newton gives out at a tangent crossing: the trace ends there.
            termination = match crossing.rescue(&mut samples, t_normalized, 0.25 * step_size) {
                true => MarchEnd::Node,
                false => MarchEnd::Stopped(CurveStop::NoStepSolves),
            };
            if termination != MarchEnd::Node {
                trace_march_exhaustion(surface1, surface2, samples.last());
            }
            break;
        };
        let length = step.length;
        let mut sample = step.sample;
        // Where the trace passes nearest its start, along the curve laid
        // over the step.
        let to_start = distance_over_step(
            surfaces,
            (current, facing),
            (&step.reached, step.heading),
            &start.point,
        );

        // Wrap periodic parameters before the domain check, closed NURBS
        // charts too (their seam bounds only the chart;
        // `geometry::chart_periods`).
        let by_surface = [(u1_range, v1_range), (u2_range, v2_range)];
        sample = on_windows(surfaces, by_surface, periods, sample, linear);
        facing = heading(surfaces, &sample, direction_sign);
        step_size = facing.map_or(50.0 * linear, |h| step.next.min(across(&h)));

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
            if crossing.closes_at_crossing(&mut samples, 0.25 * length) {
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
        if let Some(end) = crossing.push(&mut samples, sample, t_normalized, 0.25 * length) {
            return ended(samples, end);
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
pub(crate) use marching_bidirectional::march_both_ways;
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
