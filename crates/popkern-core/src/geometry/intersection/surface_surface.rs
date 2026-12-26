//! Surface-surface intersection types and API.

#[path = "surface_surface_tangential.rs"]
mod surface_surface_tangential;

#[path = "surface_surface_fitting.rs"]
mod surface_surface_fitting;
#[cfg(test)]
pub(crate) use surface_surface_fitting::{Followed, fit_marched_trace};
pub(crate) use surface_surface_fitting::{distinct_samples, fit_march_samples};
#[path = "surface_surface_implicit_seed.rs"]
mod surface_surface_implicit_seed;
#[path = "surface_surface_overlap_seed.rs"]
pub(crate) mod surface_surface_overlap_seed;
#[path = "surface_surface_torus_seed.rs"]
mod surface_surface_torus_seed;

#[path = "surface_surface_marched.rs"]
mod surface_surface_marched;
#[path = "surface_surface_trim.rs"]
mod surface_surface_trim;
use surface_surface_marched::march_seeds;

use super::surface_surface_typed::SurfaceWindow;
use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::intersection::coincident::detect_coincident_regions;
use crate::geometry::intersection::degeneracy::{DegeneracyHandler, RobustDegeneracyHandler};
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::intersection::starting_points::find_starting_points;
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
use surface_surface_trace::trace_ssi;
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
        return Ok(result.placed((surface1, surface2), tolerance));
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
    let branch_queue: Vec<(MarchSample, bool)> = starting_points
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

    march_seeds(
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
        branch_queue,
        (tolerance, handler),
        &mut results,
    )?;
    Ok(SurfaceSurfaceIntersectionResult {
        intersections: results,
    }
    .placed((surface1, surface2), tolerance))
}

#[cfg(test)]
#[path = "surface_surface_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "surface_surface_degenerate_tests.rs"]
mod degenerate_tests;

#[cfg(test)]
#[path = "surface_surface_many_curves_tests.rs"]
mod many_curves_tests;
