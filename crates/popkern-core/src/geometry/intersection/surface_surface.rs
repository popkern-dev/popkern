//! Surface-surface intersection types and API.

#[path = "surface_surface_tangential.rs"]
mod surface_surface_tangential;
use surface_surface_tangential::tangential_crossing_certificate;

#[path = "surface_surface_fitting.rs"]
mod surface_surface_fitting;
pub(crate) use surface_surface_fitting::{distinct_samples, fit_march_samples, fit_marched_trace};
#[path = "surface_surface_implicit_seed.rs"]
mod surface_surface_implicit_seed;
#[path = "surface_surface_overlap_seed.rs"]
pub(crate) mod surface_surface_overlap_seed;
use surface_surface_overlap_seed::push_rescue_seeds;
#[path = "surface_surface_torus_seed.rs"]
mod surface_surface_torus_seed;

#[path = "surface_surface_trim.rs"]
mod surface_surface_trim;
use surface_surface_trim::trim_to_windows;

use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::intersection::coincident::detect_coincident_regions;
use crate::geometry::intersection::degeneracy::{DegeneracyHandler, RobustDegeneracyHandler};
use crate::geometry::intersection::marching::{MarchSample, departures_at_ends, march};
use crate::geometry::intersection::starting_points::{find_branch_points, find_starting_points};
use crate::geometry::intersection::surface_surface_consumed::{
    ConsumedTrace, consume_march, consumed_reach, point_near_traces,
};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

#[path = "surface_surface_types.rs"]
mod surface_surface_types;
pub use surface_surface_types::{SurfaceSurfaceIntersection, SurfaceSurfaceIntersectionResult};

/// Intersect two surfaces with default degeneracy handling.
pub fn intersect_surfaces(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
) -> Result<SurfaceSurfaceIntersectionResult, CoreError> {
    intersect_surfaces_with_handler(
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        tolerance,
        &RobustDegeneracyHandler,
    )
}

/// Intersect two surfaces with a custom degeneracy handler.
///
/// The `ssi` trace topic logs one line per call: the surface types,
/// windows, and what came back — the first stop when a boolean's
/// records go missing (an analytic arm, the coincident detector, and
/// the marching path all return through here).
#[allow(clippy::too_many_arguments)]
pub fn intersect_surfaces_with_handler(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
    handler: &dyn DegeneracyHandler,
) -> Result<SurfaceSurfaceIntersectionResult, CoreError> {
    let result = intersect_surfaces_inner(
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        tolerance,
        handler,
        (&[], &[]),
    );
    trace_ssi(
        &result, surface1, surface2, u1_range, v1_range, u2_range, v2_range,
    );
    result
}

/// Intersect two surfaces with caller-supplied junction seed points.
///
/// Each seed is a 3D point known to lie ON the intersection — typically
/// an edge-face pierce point, robust exactly where the 2D seeding goes
/// blind: a narrow near-tangent lens (PK-465: a thread crest crossing a
/// tilted bore in 0.05–0.15-long segments got no seed while each end was
/// a known pierce). Seeds are projected onto both surfaces, converged by
/// the interior seeding's Newton and marched; one on a traced curve is
/// consumed by the segment dedup.
///
/// `loops` are samples already solved onto both surfaces, round overlaps
/// no curve met (`surface_surface_typed`): marched as they are, on
/// analytic pairs too, where pierce seeds are not taken (a cylinder two
/// tolerances out of a torus, TY-I 4301).
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect_surfaces_with_seeds(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
    seeds: (&[Point3], &[MarchSample]),
) -> Result<SurfaceSurfaceIntersectionResult, CoreError> {
    let result = intersect_surfaces_inner(
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        tolerance,
        &RobustDegeneracyHandler,
        seeds,
    );
    trace_ssi(
        &result, surface1, surface2, u1_range, v1_range, u2_range, v2_range,
    );
    result
}

#[path = "surface_surface_trace.rs"]
mod surface_surface_trace;
use surface_surface_trace::{trace_ssi, trace_ssi_seed};
#[path = "surface_surface_fastpath.rs"]
mod surface_surface_fastpath;

#[allow(clippy::too_many_arguments)]
fn intersect_surfaces_inner(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
    handler: &dyn DegeneracyHandler,
    (seed_points, loops): (&[Point3], &[MarchSample]),
) -> Result<SurfaceSurfaceIntersectionResult, CoreError> {
    // Analytic fast paths (exact solvers + coincidence detection);
    // `None` falls through to the marching solver.
    if let Some(result) = surface_surface_fastpath::try_analytic_pair(
        surface1, u1_range, v1_range, surface2, u2_range, v2_range, tolerance,
    )? {
        return Ok(result);
    }

    let mut results = Vec::new();

    // 1. Find starting points
    let mut starting_points = find_starting_points(
        surface1, u1_range, v1_range, surface2, u2_range, v2_range, tolerance,
    );
    // Seeds too are accepted unclamped and can carry a wrong-preimage
    // registration on self-overlapping extended bases — re-branch
    // them into the query windows (same rationale as the march's
    // `rebranch_out_of_window`). A seed the re-branch REJECTS is an
    // extrapolation phantom (far outside a window, no in-window
    // preimage) and is dropped (PK-513): every such march failed on
    // its first step after re-paying the rejected projections
    // (measured: ~18k phantom seeds at u2 in [-7, 16] for a [0, 1]
    // thread-wall window, 36k dead march directions, in one M10 stud
    // tip-chamfer build — the bulk of the cut's cost).
    let mut seed_phantom_cache = Vec::new();
    starting_points.retain_mut(|sp| {
        crate::geometry::intersection::marching::rebranch_sample_pub(
            surface1,
            u1_range,
            v1_range,
            surface2,
            u2_range,
            v2_range,
            &mut sp.sample,
            tolerance,
            &mut seed_phantom_cache,
        )
    });
    // CLOSEST-APPROACH seeding fallback for torus pairs (PK-310) —
    // mechanics and measured rationale in
    // `surface_surface_torus_seed.rs`.
    surface_surface_torus_seed::push_torus_closest_approach_seeds(
        &mut starting_points,
        surface1,
        surface2,
        tolerance,
    );

    // Caller-supplied junction seeds (see
    // [`intersect_surfaces_with_seeds`]): project each onto both
    // surfaces and converge with the same Newton the interior seeding
    // uses. A seed that fails to project or converge is dropped
    // silently — it costs the caller nothing, and the pierce points
    // callers supply can legitimately sit on face pairs that do not
    // intersect near them (an edge bounds two faces; only one may
    // carry the continuing curve).
    crate::geometry::intersection::starting_points::push_junction_seeds(
        &mut starting_points,
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        tolerance,
        seed_points,
        &mut seed_phantom_cache,
    );

    // 2. Handle tangent starting points -> coincident region detection
    let has_tangent = starting_points.iter().any(|sp| sp.is_tangent);
    let coincident_regions: Vec<SurfaceSurfaceIntersection> = if has_tangent {
        detect_coincident_regions(
            surface1, u1_range, v1_range, surface2, u2_range, v2_range, tolerance,
        )
    } else {
        Vec::new()
    };
    results.extend(coincident_regions.iter().cloned());

    // A tangent-classified seed is only accounted for when a detected
    // coincident region covers it. The tangent gate (|cos| within the
    // angular tolerance of 1) sits far above the march's own tangency
    // epsilon, so grazing CROSSINGS — fillet strip×cap contact — land
    // in this band; dropping them emitted nothing for a pair with a
    // real intersection curve (measured on the served pyramid4 body:
    // free-form-first seeding classified its only hit tangent and the
    // crossing vanished). An uncovered tangent seed is demoted to a
    // march seed when the normals still measurably diverge — sin of
    // the normal angle above the angular tolerance — because there the
    // march direction n1×n2 is numerically meaningful and the trace
    // advances. Seeds whose normals are angularly indistinguishable
    // (e.g. two sub-patches of one smooth surface touching at a split
    // corner, sin ~ 1e-9) stay dropped: their march direction is pure
    // noise and the robust handler creeps at minimum step without an
    // intersection curve to trace. Curvature comparison was tried and
    // falsified as this discriminator: at two approximately-matched
    // contact points the second-derivative readings differ above any
    // fixed gate even for genuine touches.
    let region_covers = |sample: &MarchSample| {
        coincident_regions.iter().any(|region| match region {
            SurfaceSurfaceIntersection::CoincidentRegion {
                u1_range: ur1,
                v1_range: vr1,
                u2_range: ur2,
                v2_range: vr2,
            } => {
                let within = |x: f64, r: &(f64, f64)| x >= r.0.min(r.1) && x <= r.0.max(r.1);
                within(sample.u1, ur1)
                    && within(sample.v1, vr1)
                    && within(sample.u2, ur2)
                    && within(sample.v2, vr2)
            }
            SurfaceSurfaceIntersection::Curve(_) => false,
        })
    };
    let tangent_seed_marchable = |sample: &MarchSample| {
        let n1 = surface1.normal_at(sample.u1, sample.v1);
        let n2 = surface2.normal_at(sample.u2, sample.v2);
        let norms = n1.length() * n2.length();
        if norms < (tolerance.numerical_floor() * crate::tuned_scale().powi(4)) {
            return false;
        }
        let sin_angle = n1.cross(&n2).length() / norms;
        sin_angle > tolerance.angular()
    };

    // 3. March from non-tangent, unconsumed starting points.
    //    Branch detection may add extra seeds; we process them all via a queue.
    const MAX_CURVES: usize = 20;

    // Traced polylines, tested by SEGMENT (point proximity re-marched one
    // cylinder x NURBS arc 18-20 times), each seed at `consumed_reach`.
    let mut consumed: Vec<ConsumedTrace> = Vec::new();
    let consumed_radius = tolerance.linear() * 10.0;

    // Seed the queue with every transversal starting point — plus,
    // ONLY when the pair produced no transversal seed at all, every
    // tangent-classified seed that no coincident region accounts for
    // and whose normals measurably diverge. Demoted seeds carry a
    // marker: their traces must additionally present a signed-distance
    // crossing certificate before emission (below). Both scopes exist
    // because unconditional demotion flooded callers built on the
    // tangency-silent contract — the N>=5 setback pipeline's dispatch
    // bailed on shared-boundary tangency curves, and the Gregory
    // subdivision self-intersection check declined every KP cap when
    // its diagonal sub-patches' corner-touch blob fitted into a
    // "curve" — while the grazing-only class (the sole evidence of a
    // real crossing is a tangent-classified seed) is exactly where
    // demotion is the difference between finding the curve and
    // silence.
    let no_transversal_seeds = starting_points.iter().all(|sp| sp.is_tangent);
    let mut branch_queue: Vec<(MarchSample, bool)> = starting_points
        .iter()
        .filter_map(|sp| {
            if !sp.is_tangent {
                Some((sp.sample.clone(), false))
            } else if no_transversal_seeds
                && !region_covers(&sp.sample)
                && tangent_seed_marchable(&sp.sample)
            {
                Some((sp.sample.clone(), true))
            } else {
                None
            }
        })
        .chain(loops.iter().map(|s| (s.clone(), false)))
        .collect();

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
    let march_v1 = pad_window(v1_range, periodic_v1);
    let march_u2 = pad_window(u2_range, periodic_u2);
    let march_v2 = pad_window(v2_range, periodic_v2);

    // RESCUE rungs when seeding-and-marching emits nothing: exact
    // implicit-distance sign changes on a knot-span grid (a phantom basin
    // can swallow every midpoint solve, surface_surface_implicit_seed),
    // then the loops round overlaps (surface_surface_overlap_seed).
    let mut rescues = 0;
    'rescue: loop {
        while let Some((seed, demoted)) = branch_queue.pop() {
            // Cap total curves to avoid runaway branching.
            if results.len() >= MAX_CURVES {
                break;
            }

            // Skip if already traced through this region.
            let reach = consumed_reach(consumed_radius, (surface1, surface2), &seed, tolerance);
            if point_near_traces(&seed.point, &consumed, reach) {
                trace_ssi_seed(true, &seed.point, demoted, reach, consumed.len());
                continue;
            }
            trace_ssi_seed(false, &seed.point, demoted, reach, consumed.len());

            let (samples, is_closed) = march(
                surface1, march_u1, march_v1, surface2, march_u2, march_v2, &seed, tolerance,
                handler,
            );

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
            let full_trace = ConsumedTrace::through((surface1, surface2), &samples, is_closed);

            // The entry band exists so an out-of-window seed can walk into
            // the caller's windows — it must not widen the EMITTED curve:
            // callers key curve endpoints against their own trim windows
            // (measured: 1% overhang declined the variable-radius setback
            // serve). Trim leading/trailing samples outside the caller's
            // windows, refining each trimmed end onto the exact window
            // boundary — mechanism and measured rationale in
            // `surface_surface_trim`.
            let samples = trim_to_windows(
                &samples, surface1, u1_range, v1_range, surface2, u2_range, v2_range, tolerance,
            );

            if samples.len() < 2 {
                continue; // too few samples to fit
            }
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
                reach,
            );

            // 4. Segment at UV period jumps, weld marched closure, fit
            //    (PK-304) — mechanism and measured rationale in
            //    `surface_surface_fitting::fit_marched_trace`.
            fit_marched_trace(
                &samples,
                is_closed,
                surface1,
                surface2,
                tolerance,
                &mut results,
            );

            // 5. Branches near this seed, and those leaving a tangent
            //    crossing the trace ends at.
            if results.len() < MAX_CURVES {
                let mut new_branches = find_branch_points(
                    surface1, u1_range, v1_range, surface2, u2_range, v2_range, &samples, &seed,
                    tolerance,
                );
                let windows = (
                    (surface1, (march_u1, march_v1)),
                    (surface2, (march_u2, march_v2)),
                );
                new_branches.extend(departures_at_ends(
                    &samples, windows.0, windows.1, tolerance,
                ));
                for branch in new_branches {
                    let reach =
                        consumed_reach(consumed_radius, (surface1, surface2), &branch, tolerance);
                    if !point_near_traces(&branch.point, &consumed, reach) {
                        branch_queue.push((branch, demoted));
                    }
                }
            }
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
    Ok(SurfaceSurfaceIntersectionResult {
        intersections: results,
    })
}

#[cfg(test)]
#[path = "surface_surface_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "surface_surface_degenerate_tests.rs"]
mod degenerate_tests;
