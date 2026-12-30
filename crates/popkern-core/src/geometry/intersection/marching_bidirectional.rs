//! The bidirectional march wrapper and its termination trace — split
//! from `marching.rs` (500-line cap rule).

use super::marching_crossing::Crossing;
use super::marching_rules::{Holds, Rules};
use super::{
    MarchEnd, MarchSample, Marched, exits_window, follow, march_periods, marching_span,
    principal_branch_seed,
};
#[cfg(test)]
use crate::geometry::intersection::degeneracy::DegeneracyHandler;
use crate::geometry::intersection::surface_surface_consumed::consumed_reach;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// March along a surface-surface intersection curve from a starting point.
///
/// Marches bidirectionally (+T and -T), merges results.
#[allow(clippy::too_many_arguments)]
pub(crate) fn march_both_ways(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    start: &MarchSample,
    tolerance: &Tolerance,
    rules: &Rules<'_>,
) -> Marched {
    // The SEED must sit on the principal period branch every marched
    // step is wrapped onto — mechanism and measured rationale in
    // [`principal_branch_seed`] (PK-454).
    let start = principal_branch_seed(
        start,
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        tolerance.linear(),
    );
    // A seed past the windows' entry band is on a stretch of the curve no
    // caller asked for: the stretch within it has seeds of its own.
    let windows = [u1_range, v1_range, u2_range, v2_range];
    let [(pu1, pv1), (pu2, pv2)] = march_periods(surface1, surface2);
    let periods = [pu1, pv1, pu2, pv2];
    let at = marching_span::coordinates(&start);
    if (0..4).any(|k| exits_window(at[k], windows[k], periods[k])) {
        return Marched::point(start, MarchEnd::Left);
    }
    // A seed is an estimate: solved onto the curve as every step is, and
    // refined. Off the loop of a lens two tolerances deep, every trace from
    // it closed beside its start (PK-1398); 1.8e-3 off a ball's, the loop
    // closed back over itself to reach it, a spike its face could not be
    // meshed with (FB-V).
    let start =
        seed_on_curve((surface1, surface2), &start, rules.holds, tolerance).unwrap_or(start);
    // The solve may take it over a seam: named on the windows, as every
    // step's sample is. Past a prism's seam at its corner it stood 7e-4 off
    // the wall, on the last facet run on.
    let start = super::marching_step::on_windows(
        (surface1, surface2),
        [(u1_range, v1_range), (u2_range, v2_range)],
        march_periods(surface1, surface2),
        start,
        (rules.holds, tolerance.linear()),
    );
    let start = &start;
    let windows = (
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
    );

    // A seed in the zone of a touch is on no curve but the touch's own
    // loops, each no deeper than the tolerance: found out only once
    // followed, one loop 3e-4 round took 13,446 steps and three seconds,
    // four times over (corpus QB-I 1377).
    let looks = Crossing::new(
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
        tolerance,
    );
    let crossing = rules.holds == Holds::Crossing;
    if crossing && looks.round_a_touch(std::slice::from_ref(start)) {
        return Marched::point(start.clone(), MarchEnd::Touch);
    }

    // March in +T direction.
    let (forward, forward_end) = follow(windows.0, windows.1, (start, 1.0), tolerance, rules);

    // A forward trace that CLOSED already covers the whole loop —
    // the backward march would re-trace it lap-for-lap (measured on
    // the coil-grind SSI: every closed marched loop carried 2x
    // samples as two duplicate laps that seam-splitting turned into
    // duplicate records and consolidation had to dedupe — PK-450).
    // One ending at a tangent crossing is a path to a node, never a
    // closure, however near its seed the node lies. The march's own
    // closure decides.
    let forward_closed = forward_end == MarchEnd::Closed;
    let forward_node = forward_end == MarchEnd::Node;

    // March in -T direction (only when the loop is still open).
    let (mut backward, backward_end) = if forward_closed {
        (Vec::new(), MarchEnd::Closed)
    } else {
        follow(windows.0, windows.1, (start, -1.0), tolerance, rules)
    };

    // Nothing but a touch: the surfaces meet there in a point, no curve.
    let ends_at = |end: MarchEnd| [forward_end, backward_end].contains(&end);
    if ends_at(MarchEnd::Touch) {
        return Marched::point(start.clone(), MarchEnd::Touch);
    }

    // Closed the other way round, that march is the loop: the one that
    // stopped short (at a crease no step solves across) lies on it already,
    // and joined on it left the loop open and a part of it twice.
    let closed = ends_at(MarchEnd::Closed);
    let forward = if closed && !forward_closed {
        Vec::from([start.clone()])
    } else {
        forward
    };

    // Reverse backward so it goes from far-negative to start.
    backward.reverse();

    // Merge: backward (without duplicate start) + forward.
    // backward ends at start, forward starts at start, so drop last of backward.
    if !backward.is_empty() {
        backward.pop(); // remove duplicate start point
    }
    backward.extend(forward);
    let samples = super::marching_helpers::without_back_steps(backward);
    // So where every step ran off a window's edge beside the touch, or was
    // too short for the look at it: over 64 steps of 2e-6 the surfaces lie
    // within the tolerance and read as one.
    if crossing && !forward_node && backward_end != MarchEnd::Node && looks.round_a_touch(&samples)
    {
        return Marched::point(start.clone(), MarchEnd::Touch);
    }

    // A trace a window cut beside a crossing may be all there is of an arm.
    if crossing && !ends_at(MarchEnd::Left) && looks.round_a_crossing(&samples) {
        return Marched::point(start.clone(), MarchEnd::Touch);
    }

    // A branch leaving a tangent crossing and returning to it is a path
    // between the node and itself: closed, its seam split would move the
    // node off the record's ends (a cylinder and a cone crossing at their
    // tangency, W3c).
    let backward_node = backward_end == MarchEnd::Node;
    let is_closed = closed
        || if samples.len() > 10 && !forward_node && !backward_node {
            // Two halves of a loop, each ended short of the other's start.
            let (first, last) = (&samples[0], &samples[samples.len() - 1]);
            let reach = consumed_reach(
                10.0 * tolerance.linear(),
                (surface1, surface2),
                first,
                tolerance,
            );
            first.point.distance_to(&last.point) < reach
        } else {
            false
        };

    let ends = if is_closed {
        [MarchEnd::Closed; 2]
    } else {
        [backward_end, forward_end]
    };
    Marched {
        samples,
        is_closed,
        ends,
    }
}

/// [`march_both_ways`]'s samples, and whether they close.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn march(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    start: &MarchSample,
    tolerance: &Tolerance,
    handler: &dyn DegeneracyHandler,
) -> (Vec<MarchSample>, bool) {
    let marched = march_both_ways(
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        start,
        tolerance,
        &Rules::crossing(handler),
    );
    (marched.samples, marched.is_closed)
}

/// `seed` solved onto the surfaces' curve, in the plane through it across
/// their curve's direction there, and refined; `None` where they are
/// tangent or the solve gives out.
pub(crate) fn seed_on_curve(
    (surface1, surface2): (&SurfaceGeometry, &SurfaceGeometry),
    seed: &MarchSample,
    holds: Holds,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    let surfaces = (surface1, surface2);
    let along = holds.heading(surfaces, seed, (1.0, None))?.along;
    holds.solve(surfaces, seed, (&seed.point, &along), tolerance)
}

/// One `march` trace line per directional trace naming WHY it ended —
/// "step-budget" means the trace was TRUNCATED mid-curve (every
/// legitimate ending names itself); downstream honest-decline gates
/// catch the missing span, but the cause is only visible here.
/// Exhaustion observability (`march` topic): the failed march's
/// seed frame — inter-surface angle and residual — separates
/// tangency (sin ≈ 0) from off-surface seeds and Jacobian
/// pathologies (PK-481 used it to prove 43k exhausted marches were
/// basis-extension seeds: converged and transversal but off-chart).
pub(super) fn trace_march_exhaustion(
    surface1: &crate::geometry::surface::SurfaceGeometry,
    surface2: &crate::geometry::surface::SurfaceGeometry,
    seed: Option<&MarchSample>,
) {
    use crate::geometry::surface::SurfaceEval as _;
    if crate::trace::trace_enabled("march")
        && let Some(s) = seed
    {
        let n1 = surface1.normal_at(s.u1, s.v1);
        let n2 = surface2.normal_at(s.u2, s.v2);
        let sin = match (n1.normalized(), n2.normalized()) {
            (Some(a), Some(b)) => a.cross(&b).length(),
            _ => f64::NAN,
        };
        let gap = surface1
            .point_at(s.u1, s.v1)
            .distance_to(&surface2.point_at(s.u2, s.v2));
        eprintln!(
            "  [march-fail] seed uv1 ({:.4},{:.4}) uv2 ({:.4},{:.4}) sin {sin:.3e} s1-s2 gap {gap:.3e}",
            s.u1, s.v1, s.u2, s.v2
        );
    }
}

/// The `march` trace line of a sample leaving the windows: its
/// parameters, which axes it left (`flags`: u1, v1, u2, v2) and the
/// windows.
pub(super) fn trace_march_exit(sample: &MarchSample, flags: [bool; 4], windows: [(f64, f64); 4]) {
    if crate::trace::trace_enabled("march") {
        let [a, b, c, d] = flags.map(u8::from);
        let [w0, w1, w2, w3] = windows;
        eprintln!(
            "      [march-exit] u1={:.6} v1={:.6} u2={:.6} v2={:.6} flags {a}{b}{c}{d} w1={w0:?} {w1:?} w2={w2:?} {w3:?}",
            sample.u1, sample.v1, sample.u2, sample.v2
        );
    }
}

pub(super) fn trace_march_termination(termination: MarchEnd, samples: &[MarchSample]) {
    if crate::trace::trace_enabled("march") {
        let last = &samples[samples.len() - 1].point;
        // Arc alongside the count: a budget-saturated march with arc
        // ≈ count × min-step is a tolerance-floor crawl (no new
        // geometry per step); one with real arc is a legitimate long
        // curve. The distinction picks the containment (PK-460).
        let arc: f64 = samples
            .windows(2)
            .map(|w| w[0].point.distance_to(&w[1].point))
            .sum();
        // Closest return to the start after the closure-check
        // grace window: a budget-saturated march whose return
        // distance stays large is an open drift (spiral/multi-sheet);
        // one that repeatedly passes near the start is a closure
        // detection miss (PK-460).
        let start = &samples[0].point;
        let closest_return = samples
            .iter()
            .skip(21)
            .map(|s| s.point.distance_to(start))
            .fold(f64::INFINITY, f64::min);
        eprintln!(
            "  [march] direction ended: {termination:?} after {} pts arc {arc:.4} return {closest_return:.2e} at ({:.4},{:.4},{:.4})",
            samples.len(),
            last.x,
            last.y,
            last.z
        );
    }
}
