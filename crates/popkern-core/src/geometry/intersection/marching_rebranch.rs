//! Wrong-preimage re-branching for unclamped Newton landings.
//!
//! Newton runs unclamped by design, and on a self-overlapping
//! extended basis it can converge onto a wrong preimage of the true
//! intersection point (see [`rebranch_out_of_window`]).

use super::MarchSample;
use crate::geometry::Point3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// Both surfaces' chart periods, (u, v) each: one reading a march, as a
/// NURBS chart's closure is read off its whole control net.
pub(crate) type MarchPeriods = [(Option<f64>, Option<f64>); 2];

/// [`MarchPeriods`] of a pair.
pub(crate) fn march_periods(
    surface1: &SurfaceGeometry,
    surface2: &SurfaceGeometry,
) -> MarchPeriods {
    [surface1, surface2].map(crate::geometry::chart::ChartDescriptor::periods_of)
}

/// Re-branch a converged sample whose surface parameters landed FAR
/// outside the query windows onto the in-window preimage of the same
/// 3D point, when one exists.
///
/// Newton runs unclamped by design, and on a self-overlapping
/// extended basis it can converge onto a wrong preimage: a thread
/// root band's linear profile extension covers the same helical
/// cylinder as the band itself, and a cone x band solve converged at
/// u = -16 profile-widths — the 3D point was ON the true
/// intersection, but the domain check killed the march and the pair
/// emitted nothing (measured; whether it happened flipped on a
/// 5e-17 cone-axis tilt — basin luck, not correctness). Re-project
/// the converged POINT into the window (seeded at the window
/// centre); adopt the preimage only when it reproduces the point
/// within tolerance. Landings within 10% of a span outside the
/// window are the tuned slightly-out class and are left alone.
#[allow(clippy::too_many_arguments)]
pub(crate) fn rebranch_out_of_window(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    periods: &MarchPeriods,
    sample: &mut MarchSample,
    tolerance: &Tolerance,
    phantom_cache: &mut Vec<Point3>,
) -> bool {
    // PHANTOM CACHE: consecutive Newton solves fall into the SAME
    // extrapolation basin (1428 seed solves and whole march retry
    // ladders converged onto near-identical off-surface points —
    // ~800k multisheet projections on one two-start rod cut, 5× wall
    // time). A point within the fit-slop band of the last measured
    // phantom is the same phantom; reject it without projecting.
    if phantom_cache
        .iter()
        .any(|prev| sample.point.distance_to(prev) < tolerance.linear() * 100.0)
    {
        return false;
    }
    // Only NON-PERIODIC axes can host an extrapolation phantom: a
    // periodic (or geometrically closed) axis wraps — every branch is
    // the same surface point, the march's wrap_parameter owns it, and
    // treating pre-wrap coordinates as "far" made every step of a
    // multi-turn helical march pay a multisheet projection (measured:
    // the two-start rod serve went 24s → 121s).
    let [(p1u, p1v), (p2u, p2v)] = periods.map(|(u, v)| (u.is_some(), v.is_some()));
    let far = |x: f64, r: (f64, f64), periodic: bool| -> bool {
        if periodic {
            return false;
        }
        let span = (r.1 - r.0).abs().max(1e-12);
        x < r.0 - 0.1 * span || x > r.1 + 0.1 * span
    };
    let fix = |surface: &SurfaceGeometry,
               ur: (f64, f64),
               vr: (f64, f64),
               periodic: (bool, bool),
               u: &mut f64,
               v: &mut f64,
               p: &Point3|
     -> bool {
        // Past a pole the chart runs back over the surface with its
        // normal turned: the march's n1 × n2 turned with it, and a trace
        // crossing a ball's pole walked 2e-5 back and forth over it four
        // times, a fold its surfaces could not show (generated corpus
        // CS-X 7156, PK-1400).
        if let Some((nu, nv)) = crate::geometry::chart::ops::before_singular_row(
            surface,
            tolerance,
            (*u, *v),
            p,
            tolerance.linear(),
        ) {
            (*u, *v) = (nu, nv);
        }
        // Past a clamped chart's closure the solve ran on the end span
        // carried on, and the parameters it wraps to name another point.
        // A step over the seam (under a quarter of the domain) leaves them
        // apart by no more than the step
        // (a prism's corner on its seam: the trace's splitter pins it);
        // beside an ellipsoid's pole, where a span of u is no distance, a
        // seed at u = 1.046 wrapped to 0.046 stood 0.14 off its point and
        // the trace from it wandered 538 steps in 1.6e-3 (generated corpus
        // CB-V 8310, PK-1400).
        let strays = |(wu, wv): (f64, f64)| {
            let gap = surface.point_at(wu, wv).distance_to(p);
            let (du, dv) = surface.first_partials(wu, wv);
            let past = crate::geometry::chart::ops::overshoot(surface, (*u, *v));
            let ((u0, u1), (v0, v1)) = surface.parameter_range();
            let a_step = past.0 <= 0.25 * (u1 - u0) && past.1 <= 0.25 * (v1 - v0);
            let step = past.0 * du.length() + past.1 * dv.length();
            gap > tolerance.linear() && !(a_step && gap <= 2.0 * step)
        };
        if let Some((wu, wv)) = crate::geometry::chart::ops::wrapped_past_closure(surface, (*u, *v))
            .filter(|w| strays(*w))
        {
            let near = crate::geometry::uv_projection::project_point_to_uv_near(surface, p, wu, wv);
            let holds =
                |q: &(f64, f64)| surface.point_at(q.0, q.1).distance_to(p) <= tolerance.linear();
            let Some(q) = near
                .filter(holds)
                .or_else(|| surface.closest_point(p).filter(holds))
            else {
                return false;
            };
            (*u, *v) = q;
        }
        if !far(*u, ur, periodic.0) && !far(*v, vr, periodic.1) {
            return true;
        }
        // HULL PROOF (PK-513): a NURBS surface lies in the union of
        // its span control-net boxes, and adoption below requires a
        // preimage within 10x linear. A point farther than that from
        // every span box can never re-branch — reject it without the
        // multi-start projection (phantom seeds on a thread wall's
        // extended basis paid one each, ~18k per chamfer cut).
        if let SurfaceGeometry::Nurbs(ns) = surface
            && let Some(field) = ns.projection_seed_field()
            && !field.may_reach(p, tolerance.linear() * 10.0)
        {
            return false;
        }
        // The multi-sheet projector (PK-446/PK-452): a window-centre
        // seeded local walk lands on the adjacent coil turn of a
        // helical basis; the multi-start projector picks the true
        // sheet.
        let seed = (0.5 * (ur.0 + ur.1), 0.5 * (vr.0 + vr.1));
        let candidate = crate::geometry::uv_projection::project_point_to_uv_multisheet(surface, p)
            .or_else(|| {
                crate::geometry::uv_projection::project_point_to_uv_near(surface, p, seed.0, seed.1)
            });
        if crate::trace::trace_enabled("march") {
            eprintln!(
                "      [rebranch] far ({:.3},{:.3}) w {ur:?} {vr:?} -> {candidate:?} d={:?}",
                *u,
                *v,
                candidate.map(|(nu, nv)| surface.point_at(nu, nv).distance_to(p))
            );
        }
        if let Some((nu, nv)) = candidate
            && !far(nu, ur, periodic.0)
            && !far(nv, vr, periodic.1)
            && surface.point_at(nu, nv).distance_to(p) < tolerance.linear() * 10.0
        {
            *u = nu;
            *v = nv;
            return true;
        }
        // Far outside AND the point does not re-project onto the
        // in-window surface: the solve converged on the EXTRAPOLATED
        // basis — a phantom, not an intersection of the real faces.
        false
    };
    let point = sample.point;
    let ok1 = fix(
        surface1,
        u1_range,
        v1_range,
        (p1u, p1v),
        &mut sample.u1,
        &mut sample.v1,
        &point,
    );
    let ok2 = ok1
        && fix(
            surface2,
            u2_range,
            v2_range,
            (p2u, p2v),
            &mut sample.u2,
            &mut sample.v2,
            &point,
        );
    let ok = ok1 && ok2;
    if !ok {
        if phantom_cache.len() >= 16 {
            phantom_cache.remove(0);
        }
        phantom_cache.push(point);
    }
    ok
}

/// The parameters of `p` on `surface`, `uv` where they name it within
/// `linear`; else those found again from there, and `uv` where it is not on
/// the surface. A ball's seed at u = -0.233, past its seam on the end span
/// carried on, wrapped to 0.767, a place 2.7e-5 from the seed's at 0.849:
/// the march from there ran onto another of the balls' curves and over the
/// pole, and the curve came back three times (corpus BB-O 1009).
pub(super) fn named_again(
    surface: &SurfaceGeometry,
    uv: (f64, f64),
    p: &Point3,
    linear: f64,
) -> (f64, f64) {
    let holds = |q: &(f64, f64)| surface.point_at(q.0, q.1).distance_to(p) <= linear;
    if holds(&uv) {
        return uv;
    }
    crate::geometry::uv_projection::project_point_to_uv_near(surface, p, uv.0, uv.1)
        .filter(holds)
        .or_else(|| surface.closest_point(p).filter(holds))
        .unwrap_or(uv)
}

/// Public-in-crate wrapper over [`rebranch_out_of_window`] for the
/// seed phase (see the call in `surface_surface.rs`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn rebranch_sample_pub(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    sample: &mut MarchSample,
    tolerance: &Tolerance,
    phantom_cache: &mut Vec<Point3>,
) -> bool {
    rebranch_out_of_window(
        surface1,
        u1_range,
        v1_range,
        surface2,
        u2_range,
        v2_range,
        &march_periods(surface1, surface2),
        sample,
        tolerance,
        phantom_cache,
    )
}

#[cfg(test)]
#[path = "marching_rebranch_tests.rs"]
mod tests;
