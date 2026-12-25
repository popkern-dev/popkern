//! The bidirectional march wrapper and its termination trace — split
//! from `marching.rs` (500-line cap rule).

use super::{MarchEnd, MarchSample, march_one_direction, principal_branch_seed};
use crate::geometry::intersection::degeneracy::DegeneracyHandler;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// March along a surface-surface intersection curve from a starting point.
///
/// Marches bidirectionally (+T and -T), merges results.
/// Returns `(samples, is_closed)`.
#[allow(dead_code, clippy::too_many_arguments)]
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
    let run = |refine| {
        trace(
            surface1, u1_range, v1_range, surface2, u2_range, v2_range, start, tolerance, handler,
            refine,
        )
    };
    let (samples, is_closed, stopped_short) = run(true);
    if !stopped_short {
        return (samples, is_closed);
    }
    // About a tangent crossing the surfaces lie within the tolerance of
    // each other far wider than it, and the vertices there are decided by
    // where the records pass (PK-1292 owns the zone): a trace ending at one
    // keeps its samples as accepted. Refined, a cone's and a torus's
    // records ran 1e-5 beside a rim's hit, their ends on neither. So does a
    // trace stalled short: creeping round a parabola's vertex 5e-6 from a
    // cone's apex the refined samples met it, and the trace as accepted
    // ran on to the window (PC-K 299).
    let (samples, is_closed, _) = run(false);
    (samples, is_closed)
}

/// The trace through `start` both ways: its samples, whether it closed,
/// and whether either way ended at a tangent crossing or stalled. `refine` brings each sample
/// onto the curve.
#[allow(clippy::too_many_arguments)]
fn trace(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    start: &MarchSample,
    tolerance: &Tolerance,
    handler: &dyn DegeneracyHandler,
    refine: bool,
) -> (Vec<MarchSample>, bool, bool) {
    // The SEED must sit on the principal period branch every marched
    // step is wrapped onto — mechanism and measured rationale in
    // [`principal_branch_seed`] (PK-454).
    let start = principal_branch_seed(
        start, surface1, u1_range, v1_range, surface2, u2_range, v2_range,
    );
    // A seed is an estimate: solved onto the curve as every step is, and
    // refined. Off the loop of a lens two tolerances deep, every trace from
    // it closed beside its start (PK-1398); 1.8e-3 off a ball's, the loop
    // closed back over itself to reach it, a spike its face could not be
    // meshed with (FB-V).
    let start = match refine {
        true => seed_on_curve((surface1, surface2), &start, tolerance).unwrap_or(start),
        false => start,
    };
    let start = &start;

    // March in +T direction.
    let (forward, forward_end) = march_one_direction(
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        start,
        (1.0, refine),
        tolerance,
        handler,
    );

    // A forward trace that CLOSED already covers the whole loop —
    // the backward march would re-trace it lap-for-lap (measured on
    // the coil-grind SSI: every closed marched loop carried 2x
    // samples as two duplicate laps that seam-splitting turned into
    // duplicate records and consolidation had to dedupe — PK-450).
    // One ending at a tangent crossing is a path to a node, never a
    // closure, however near its seed the node lies. The march's own
    // closure decides: a second test here (twice the mean step, reached
    // past twice that) called a loop of 18 steps open that the march had
    // closed, and the backward march traced it again (scene 1043).
    let forward_closed = forward_end == MarchEnd::Closed;
    let forward_node = forward_end == MarchEnd::Node;

    // March in -T direction (only when the loop is still open).
    let (mut backward, backward_end) = if forward_closed {
        (Vec::new(), MarchEnd::Open)
    } else {
        march_one_direction(
            surface1,
            u1_range,
            v1_range,
            surface2,
            u2_range,
            v2_range,
            start,
            (-1.0, refine),
            tolerance,
            handler,
        )
    };

    // Nothing but a touch: the surfaces meet there in a point, no curve.
    if [forward_end, backward_end].contains(&MarchEnd::Touch) {
        return (vec![start.clone()], false, false);
    }

    // Reverse backward so it goes from far-negative to start.
    backward.reverse();

    // Merge: backward (without duplicate start) + forward.
    // backward ends at start, forward starts at start, so drop last of backward.
    if !backward.is_empty() {
        backward.pop(); // remove duplicate start point
    }
    backward.extend(forward);
    let samples = super::marching_helpers::without_back_steps(backward);

    // Check if closed: last sample within a step-sized tolerance of first.
    // The march steps in discrete increments, so exact closure is impossible.
    // Use the average step length as the closure tolerance.
    let avg_step = if samples.len() > 1 {
        let total_arc: f64 = samples
            .windows(2)
            .map(|w| w[0].point.distance_to(&w[1].point))
            .sum();
        total_arc / (samples.len() - 1) as f64
    } else {
        tolerance.linear()
    };
    let closure_tol = (avg_step * 2.0).max(tolerance.linear());
    // A branch leaving a tangent crossing and returning to it is a path
    // between the node and itself: closed, its seam split would move the
    // node off the record's ends (a cylinder and a cone crossing at their
    // tangency, W3c).
    let backward_node = backward_end == MarchEnd::Node;
    let is_closed = forward_closed
        || if samples.len() > 10 && !forward_node && !backward_node {
            let first = &samples[0];
            let last = &samples[samples.len() - 1];
            first.point.distance_to(&last.point) < closure_tol
        } else {
            false
        };

    let stalled = [forward_end, backward_end].contains(&MarchEnd::Stalled);
    (samples, is_closed, forward_node || backward_node || stalled)
}

/// `seed` solved onto the surfaces' curve, in the plane through it across
/// their curve's direction there, and refined; `None` where they are
/// tangent or the solve gives out.
fn seed_on_curve(
    (surface1, surface2): (&SurfaceGeometry, &SurfaceGeometry),
    seed: &MarchSample,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    use super::marching_newton::{march_project_with_iters, polished};
    let along = surface1
        .normal_at(seed.u1, seed.v1)
        .cross(&surface2.normal_at(seed.u2, seed.v2))
        .normalized()?;
    let (on, _) = march_project_with_iters(
        surface1,
        seed.u1,
        seed.v1,
        surface2,
        seed.u2,
        seed.v2,
        &seed.point,
        &along,
        tolerance,
    )?;
    Some(polished((surface1, surface2), &on, &along, tolerance.linear()).unwrap_or(on))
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

pub(super) fn trace_march_termination(termination: &str, samples: &[MarchSample]) {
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
            "  [march] direction ended: {termination} after {} pts arc {arc:.4} return {closest_return:.2e} at ({:.4},{:.4},{:.4})",
            samples.len(),
            last.x,
            last.y,
            last.z
        );
    }
}
