//! Cylinder×sphere with the sphere's centre off the cylinder's axis:
//! the ruling scan (`ruling_pierce`). Along the ruling at angle θ,
//! `o(θ) + t·a` (unit `a`), the sphere is met where
//! `t² + 2(a·d)t + |d|² − R² = 0`, `d = o(θ) − c`; sweeping θ yields
//! the exact branch structure. The marching path traced a ball bored
//! off its centre as one loop distorted and the other collapsed to a
//! point, and the boolean served the ball unchanged (brep-bench
//! boolean/offset-hole-sphere: volume 33510 for 29241).
//!
//! The samples are exact surface points; the fit through them is
//! densified until it lies on both surfaces within a tenth of the
//! linear tolerance. A branch through a pole of the sphere's chart is
//! cut there (`split_at_poles`); loops sweeping the longitude round a
//! pole decline to the marching path unless one was refined beside it.

use popkern_math::PortableMath;
use std::f64::consts::TAU;

use super::cylinder_cylinder_singular::{reach_band, singular_crossings};
use super::cylinder_sphere_singular::{
    refine_singular_sweeps, singular_safe_longitudes, split_at_singular_points, unwrap,
};
use crate::error::CoreError;
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::curve_account::branch_ends;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, fit_march_samples,
};
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

const LOOP_SAMPLES: usize = 512;
const MAX_LOOP_SAMPLES: usize = 16_384;
const FIT_BUDGET: f64 = 0.1;
/// The largest sphere-chart longitude step the scan fits (radians).
const SINGULAR_SWEEP: f64 = 0.25;

/// The pierce of the cylinder `(origin, axis, rc)` and the sphere
/// `(center, rs)`; `swapped` when the caller's first surface is the
/// sphere. `cyl_v` is the cylinder's requested height window.
#[allow(clippy::too_many_arguments)]
pub(super) fn pierce(
    origin: Point3,
    axis: Vec3,
    rc: f64,
    cyl_v: (f64, f64),
    center: Point3,
    rs: f64,
    (cyl_surface, sphere_surface): (&SurfaceGeometry, &SurfaceGeometry),
    tolerance: &Tolerance,
    swapped: bool,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let a = axis.normalized()?;
    let SurfaceGeometry::Sphere {
        axis: sphere_axis, ..
    } = sphere_surface
    else {
        return None;
    };
    // The sphere's axis frames its longitudes; its singular points are the
    // chart service's (the descriptor's singular rows).
    let frame_axis = sphere_axis.normalized()?;
    let singular: Vec<Point3> =
        crate::geometry::chart::ChartDescriptor::of(sphere_surface, tolerance)
            .singular_rows
            .iter()
            .map(|r| r.point)
            .collect();
    let near_singular = |p: Point3| {
        singular
            .iter()
            .map(|q| q.distance_to(&p))
            .fold(f64::INFINITY, f64::min)
    };
    let (e1, e2) = orthonormal_basis(a);
    let (rc, rs) = (rc.abs(), rs.abs());
    let foot = |theta: f64| origin + e1 * (rc * theta.pcos()) + e2 * (rc * theta.psin());
    // t² + b t + c with b = 2 a·d, c = |d|² − R².
    let quad = |theta: f64| -> (f64, f64, f64) {
        let d = foot(theta) - center;
        let b = 2.0 * a.dot(&d);
        let c = d.dot(&d) - rs * rs;
        (b * b - 4.0 * c, b, c)
    };
    let discs: Vec<f64> = (0..LOOP_SAMPLES)
        .map(|i| quad(i as f64 / LOOP_SAMPLES as f64 * TAU).0)
        .collect();
    let lin = tolerance.linear();
    let bands = (lin * lin, reach_band(1.0, rs, lin));
    if discs.iter().all(|&d| d <= 0.0)
        && super::ruling_pierce::sub_sample_peaks(&quad, &discs, bands.0).is_empty()
    {
        return Some(Vec::new());
    }
    let crossings = singular_crossings(&quad, &discs, 1.0, bands.1);
    // The axial position `t` of a ruling point is the cylinder's chart
    // v up to the origin's own offset (v = (p − origin)·axis / |axis|²).
    let cyl_chart = |p: Point3, prev: Option<f64>| -> (f64, f64) {
        let rel = p - origin;
        let v = rel.dot(&axis) / axis.length_squared();
        let u = unwrap(rel.dot(&e2).patan2(rel.dot(&e1)), prev);
        (u, v)
    };
    let sphere_chart = |p: Point3, prev: Option<f64>| -> Option<(f64, f64)> {
        let (u, v) = project_point_to_uv(sphere_surface, &p)?;
        Some((unwrap(u, prev), v))
    };
    // The sphere's singular points lying on the cylinder: a branch
    // through one is split there (`split_at_singular_points`).
    let on_cylinder: Vec<Point3> = singular
        .iter()
        .copied()
        .filter(|p| {
            let rel = *p - origin;
            let off = (rel - a * rel.dot(&a)).length();
            (off - rc).abs() <= tolerance.linear()
        })
        .collect();
    let pad = (cyl_v.1 - cyl_v.0).abs() * 0.5 + tolerance.linear();
    let mut density = LOOP_SAMPLES;
    loop {
        let (loops, open) =
            super::ruling_pierce::ruling_loops(&quad, &discs, 1.0, &crossings, density, bands);
        let mut worst = 0.0_f64;
        let mut results = Vec::new();
        let (p1, p2) = orthonormal_basis(frame_axis);
        let longitude = |p: Point3| {
            let d = p - center;
            d.dot(&p2).patan2(d.dot(&p1))
        };
        let floor = 1e-3 * tolerance.linear();
        let off_singular = |p: Point3| near_singular(p);
        let root_near = |theta: f64, near: f64| {
            let (disc, b, _) = quad(theta);
            let s = disc.max(0.0).sqrt();
            let (lo, hi) = (0.5 * (-b - s), 0.5 * (-b + s));
            if (lo - near).abs() <= (hi - near).abs() {
                lo
            } else {
                hi
            }
        };
        let pieces = loops.iter().flat_map(|pts| {
            let before = pts.len();
            let pts = refine_singular_sweeps(
                pts,
                &|theta, t| foot(theta) + a * t,
                &longitude,
                &root_near,
                (floor, tolerance.linear(), &off_singular),
            );
            let refined = pts.len() > before;
            let points: Vec<Point3> = pts.iter().map(|&(theta, t)| foot(theta) + a * t).collect();
            split_at_singular_points(points, !open, &on_cylinder)
                .into_iter()
                .map(move |(piece, closed)| (piece, closed, refined))
        });
        // One answer for all loops: one refined beside a pole keeps all (a
        // decline for the other lost it to a stalled march, scene 1337).
        let pieces: Vec<_> = pieces.collect();
        let refined = pieces.iter().any(|p| p.2);
        for (points, closed, _) in pieces {
            if points.len() < 4 {
                continue;
            }
            let mut samples = Vec::with_capacity(points.len());
            let (mut uc, mut us) = (None, None);
            // The branch's tangent at a pole: across both normals,
            // the sphere's the pole axis and the cylinder's radial.
            let tangent_at = |p: Point3| -> Option<Vec3> {
                let rel = p - origin;
                let radial = (rel - a * rel.dot(&a)).normalized()?;
                let t = frame_axis.cross(&radial);
                (t.length() > 1e-3).then_some(t)
            };
            let longitudes =
                singular_safe_longitudes(&points, &near_singular, sphere_chart, tangent_at)?;
            for (k, &p) in points.iter().enumerate() {
                let (cu, cv) = cyl_chart(p, uc);
                let (raw_u, sv) = sphere_chart(p, us)?;
                let su = longitudes[k].map_or(raw_u, |u| unwrap(u, us));
                // Near the sphere chart's pole a loop sweeps longitude
                // faster than θ steps: the fit there is not this
                // scan's to make (a rod beside a sphere's poles lost
                // its faces' areas). Decline to the marching path,
                // which owns pole sweeps (PK-1055).
                if us.is_some_and(|prev: f64| (su - prev).abs() > SINGULAR_SWEEP) {
                    return None;
                }
                uc = Some(cu);
                us = Some(su);
                let ((u1, v1), (u2, v2)) = if swapped {
                    ((su, sv), (cu, cv))
                } else {
                    ((cu, cv), (su, sv))
                };
                samples.push(MarchSample {
                    u1,
                    v1,
                    u2,
                    v2,
                    point: p,
                });
            }
            // A loop round the chart's pole winds its longitude a whole
            // turn, its sphere pcurve closing a period on as a latitude
            // circle's does. Passing close enough to the pole that its
            // steps there were refined (`refine_pole_sweeps`), it is
            // fitted here: left to the marching path, a rod whose wall
            // passed 2e-6 beside a ball's pole lost half its loop as a
            // duplicate record and the union served the rod alone
            // (PK-1176). Farther off, the marching path's records (cut
            // at the chart's seam) keep a rod holding the poles at one
            // volume through every turn to 3e-9, where the fitted ring,
            // cut at the face's seam and joined again, read 2.7e-6 off.
            let sphere_u = |s: &MarchSample| if swapped { s.u1 } else { s.u2 };
            // Through a tangent crossing (a double root of the rulings,
            // `crossings`) the scan keeps the loop: the marching path
            // cannot follow a branch through the singular point, and
            // left with a cylinder and ball tangent there it emitted
            // fragments a fraction of a millimetre long round it.
            if !refined
                && crossings.is_empty()
                && let (Some(first), Some(last)) = (samples.first(), samples.last())
                && (sphere_u(last) - sphere_u(first)).abs() > std::f64::consts::PI
            {
                return None;
            }
            let cyl_vs = samples.iter().map(|s| if swapped { s.v2 } else { s.v1 });
            if !cyl_vs
                .into_iter()
                .any(|v| v > cyl_v.0 - pad && v < cyl_v.1 + pad)
            {
                continue;
            }
            // The fit's first pcurve is the caller's first surface's: the
            // sphere's when `swapped`.
            let (first, second) = if swapped {
                (sphere_surface, cyl_surface)
            } else {
                (cyl_surface, sphere_surface)
            };
            match fit_march_samples((first, second), &samples, (closed, branch_ends(closed))) {
                Ok(curve) => {
                    worst = worst.max(super::ruling_pierce::fit_deviation(
                        &curve,
                        first,
                        second,
                        samples.len(),
                    ));
                    results.push(SurfaceSurfaceIntersection::Curve(Box::new(curve)));
                }
                Err(CoreError::PreconditionFailed(_)) => continue,
                Err(_) => return None,
            }
        }
        if worst <= FIT_BUDGET * tolerance.linear() || density >= MAX_LOOP_SAMPLES {
            return Some(results);
        }
        density *= 2;
    }
}

#[cfg(test)]
#[path = "cylinder_sphere_pierce_tests.rs"]
mod tests;
