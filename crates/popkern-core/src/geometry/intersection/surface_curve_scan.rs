//! Crossings the grid's Newton seeds miss (G4): the curve's signed gap
//! to the surface scanned along each segment the grid kept, its sign
//! changes bracketed and refined.
//!
//! The grid seeds Newton at a cell's middle and at the curve sample
//! nearest it; a shallow crossing (an edge meeting a sphere at 8°) lies
//! outside both basins and the pair reported no root (measured: a
//! blended box's NURBS edge crossing a ball, a degree-9 segment over
//! t in [0, 1] with its one crossing at t = 0.2256; the edge-face scan
//! had no hit and the record ending there was the vertex's only
//! source; and a cylinder's ruling crossing a revolved NURBS face
//! twice at their tangent crossing, the grid finding one). The gap is
//! the exact signed distance for planes, spheres, cylinders, cones and
//! tori, and for a NURBS surface the distance along the normal at the
//! point's foot, projected by Gauss-Newton from the last foot found
//! (the global multi-start projection per sample took freeform scenes
//! that served in 7 to 56 s past a minute; the global one seeds the
//! first and stands in where the local one fails, and every root is
//! confirmed on the surface by it). The gap changes by at most the curve's arc between two samples, so an
//! interval whose two gaps sum to more than its arc holds no root it
//! could hide (an even number of crossings), and any other is halved
//! until it is shorter than the linear tolerance. An interval whose
//! two gaps both lie within the tolerance is the curve on the surface
//! there (an overlap, or a touch's patch): it is the overlap and touch
//! paths', and scanning it would read rounding as sign changes. A root
//! is kept only on the surface within the tolerance and inside the
//! window. Tangential touches (no sign change) stay the Newton path's
//! and `surface_curve_touch`'s.

use crate::geometry::Point3;
use crate::geometry::curve::{CurveEval, CurveGeometry};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

/// A root: curve parameter, surface (u, v), point.
pub(super) type Root = (f64, f64, f64, Point3);

/// Samples per kept segment before refinement.
const SAMPLES: usize = 32;
/// Halving depth past the samples.
const MAX_DEPTH: u32 = 14;
/// Bisection steps refining a bracket.
const BISECT: usize = 80;

/// The signed gap of `p` to `surface` by the exact distance, for
/// planes, spheres, cylinders, cones and tori; `None` for any other
/// surface (a NURBS surface's is the scan's warm-started projection).
fn signed_gap(surface: &SurfaceGeometry, p: &Point3) -> Option<f64> {
    match surface {
        SurfaceGeometry::Plane { origin, normal, .. } => {
            let n = normal.normalized()?;
            Some((*p - *origin).dot(&n))
        }
        SurfaceGeometry::Sphere { center, radius, .. } => Some(p.distance_to(center) - radius),
        SurfaceGeometry::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let a = axis.normalized()?;
            let q = *p - *origin;
            Some((q - a * q.dot(&a)).length() - radius)
        }
        SurfaceGeometry::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let a = axis.normalized()?;
            let q = *p - *apex;
            let h = q.dot(&a);
            let rho = (q - a * h).length();
            let (s, c) = (half_angle.psin(), half_angle.pcos());
            // Along the generator from the apex: the line's distance;
            // behind the apex: the apex's.
            Some(if rho * s + h * c >= 0.0 {
                rho * c - h * s
            } else {
                q.length()
            })
        }
        SurfaceGeometry::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => {
            let a = axis.normalized()?;
            let q = *p - *center;
            let h = q.dot(&a);
            let rho = (q - a * h).length();
            Some(((rho - major_radius).powi(2) + h * h).sqrt() - minor_radius)
        }
        SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => None,
    }
}

/// The crossings of `curve` with `surface` over `segments` (curve
/// parameter intervals the grid kept), as roots inside `(u_range,
/// v_range)` with the surface's periods.
pub(super) fn scan_crossings(
    surface: &SurfaceGeometry,
    (u_range, v_range): ((f64, f64), (f64, f64)),
    curve: &CurveGeometry,
    segments: &[(f64, f64)],
    periods: (Option<f64>, Option<f64>),
    tolerance: &Tolerance,
) -> Vec<Root> {
    let mut out = Vec::new();
    let analytic = signed_gap(surface, &curve.point_at(0.0)).is_some();
    let nurbs = match surface {
        SurfaceGeometry::Nurbs(n) => Some(n),
        SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Cone { .. }
        | SurfaceGeometry::Sphere { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => None,
    };
    if !analytic && nurbs.is_none() {
        return out;
    }
    // The last foot on a NURBS surface: the next sample's seed.
    let seed = std::cell::Cell::new(None::<(f64, f64)>);
    let gap = |t: f64| -> Option<f64> {
        let p = curve.point_at(t);
        let Some(n) = nurbs else {
            return signed_gap(surface, &p);
        };
        let foot = seed
            .get()
            .and_then(|s| n.closest_point_near(&p, s))
            .or_else(|| surface.closest_point(&p))?;
        seed.set(Some(foot));
        let normal = surface.normal_at(foot.0, foot.1).normalized()?;
        Some((p - surface.point_at(foot.0, foot.1)).dot(&normal))
    };
    for &(a, b) in segments {
        if b.is_nan() || a.is_nan() || b <= a {
            continue;
        }
        let mut prev: Option<(f64, f64)> = None;
        for k in 0..=SAMPLES {
            let t = a + (b - a) * k as f64 / SAMPLES as f64;
            let Some(g) = gap(t) else {
                prev = None;
                continue;
            };
            if let Some((t0, g0)) = prev {
                interval(&gap, curve, (t0, g0), (t, g), 0, tolerance, &mut |t| {
                    if let Some(r) =
                        accept(surface, curve, t, (u_range, v_range), periods, tolerance)
                    {
                        out.push(r);
                    }
                });
            }
            prev = Some((t, g));
        }
    }
    out
}

/// One interval: refine a sign change, halve one that could hide a pair.
fn interval(
    gap: &dyn Fn(f64) -> Option<f64>,
    curve: &CurveGeometry,
    (t0, g0): (f64, f64),
    (t1, g1): (f64, f64),
    depth: u32,
    tolerance: &Tolerance,
    found: &mut dyn FnMut(f64),
) {
    let lin = tolerance.linear();
    if g0.abs() <= lin && g1.abs() <= lin {
        return;
    }
    if g0 == 0.0 {
        return found(t0);
    }
    if g0 * g1 < 0.0 {
        if let Some(t) = bisect(gap, (t0, g0), (t1, g1)) {
            found(t);
        }
        return;
    }
    let arc = arc_bound(curve, t0, t1);
    if g0.abs() + g1.abs() > arc || depth >= MAX_DEPTH || arc <= tolerance.linear() {
        return;
    }
    let tm = 0.5 * (t0 + t1);
    let Some(gm) = gap(tm) else { return };
    interval(gap, curve, (t0, g0), (tm, gm), depth + 1, tolerance, found);
    interval(gap, curve, (tm, gm), (t1, g1), depth + 1, tolerance, found);
}

/// An upper estimate of the curve's arc over `[t0, t1]`: the chord
/// through its middle, doubled for the bend between samples.
fn arc_bound(curve: &CurveGeometry, t0: f64, t1: f64) -> f64 {
    let (p0, pm, p1) = (
        curve.point_at(t0),
        curve.point_at(0.5 * (t0 + t1)),
        curve.point_at(t1),
    );
    2.0 * (p0.distance_to(&pm) + pm.distance_to(&p1))
}

/// The root of a bracket by bisection on the gap's sign.
fn bisect(
    gap: &dyn Fn(f64) -> Option<f64>,
    (mut a, mut ga): (f64, f64),
    (mut b, _gb): (f64, f64),
) -> Option<f64> {
    for _ in 0..BISECT {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        let gm = gap(m)?;
        if gm == 0.0 {
            return Some(m);
        }
        if (gm < 0.0) == (ga < 0.0) {
            (a, ga) = (m, gm);
        } else {
            b = m;
        }
    }
    Some(0.5 * (a + b))
}

/// A root on the surface within the tolerance and in the window.
fn accept(
    surface: &SurfaceGeometry,
    curve: &CurveGeometry,
    t: f64,
    (u_range, v_range): ((f64, f64), (f64, f64)),
    (u_period, v_period): (Option<f64>, Option<f64>),
    tolerance: &Tolerance,
) -> Option<Root> {
    let p = curve.point_at(t);
    let (u, v) = surface.closest_point(&p)?;
    if surface.point_at(u, v).distance_to(&p) > tolerance.linear() {
        return None;
    }
    let slack = tolerance.parametric_base();
    let u = super::surface_curve_pair_roots::lift_into_window(u, u_range, slack, u_period)?;
    let v = super::surface_curve_pair_roots::lift_into_window(v, v_range, slack, v_period)?;
    Some((t, u, v, p))
}

#[cfg(test)]
#[path = "surface_curve_scan_tests.rs"]
mod tests;
