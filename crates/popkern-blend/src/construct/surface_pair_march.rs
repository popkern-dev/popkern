//! Marched intersection of two surfaces between known endpoints, and
//! the common point of several surfaces (PK-528, PK-530).
//!
//! Used where no analytic form exists: mitre seams between
//! mixed-radius or fitted strips (`blend_mitre_corner`), and fitted
//! strips running out into a fan of planar faces (`terminal_fan_end`).
//!
//! - **Common point.** Gauss–Newton on the surfaces' signed distances
//!   `(P − foot_i)·n_i`, each foot a hint-seeded projection, from a
//!   start point. It is accepted only when every surface lies within
//!   `pos_tol` of P, measured as the full point-to-foot distance so
//!   that a projection clamped at a patch border cannot pass.
//! - **Intersection curve.** The kernel's one marcher follows it from
//!   between the endpoints to each (`crossing_between`), so it may leave
//!   from where the surfaces are tangent, as two strips are at a shared
//!   rail crossing. The 3-D curve is a degree-3 interpolant through the
//!   samples even along the followed curve, the endpoints in place of its
//!   ends, gated at every span midpoint; the count doubles until it holds.
//!   The follower's own stations close up at an end, where an endpoint
//!   5e-10 beside the curve turned a cubic through them 4e-4 off.
//! - **Pcurves.** The same samples are projected into each chart,
//!   seeded at the start's neighbour chart point and unwrapped onto
//!   each predecessor's period branch.

use popkern_core::geometry::fitting::interpolate_curve;
use popkern_core::geometry::fitting::sample_ladder::sample_ladder;
use popkern_core::geometry::intersection::crossing_between::crossing_between;
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{CurveEval, CurveGeometry, CurveOnEdge, Point3, SurfaceEval, Vec3};

use popkern_core::tolerance::Tolerance;

use crate::types::BlendSeamCornerDeclineReason as SeamReason;

use super::blend_seam_corner_march::authoring::{chart_pcurve, chord_params};
use super::blend_seam_corner_swept::{project_seeded, surface_distance};

/// Gauss–Newton cap for the common point. The solve converges
/// quadratically from a nearby start, and the cap bounds a solve with
/// no common point.
const MAX_ITERATIONS: usize = 60;

/// The coarsest sample count tried per curve; the fit doubles from it
/// (`sample_ladder`) until the cubic holds both surfaces between samples.
const SEAM_SAMPLES: usize = 17;

/// The point near `start` on every surface, or `None`.
pub(super) fn solve_common_point(
    strips: &[&SurfaceGeometry],
    start: Point3,
    reach: f64,
    pos_tol: f64,
) -> Option<Point3> {
    let mut hints: Vec<Option<(f64, f64)>> = vec![None; strips.len()];
    let mut p = start;
    for _ in 0..MAX_ITERATIONS {
        let mut jtj = [[0.0_f64; 3]; 3];
        let mut jtf = [0.0_f64; 3];
        let mut worst = 0.0_f64;
        for (geom, hint) in strips.iter().zip(hints.iter_mut()) {
            let (u, v) = project_seeded(geom, &p, *hint)?;
            *hint = Some((u, v));
            let foot = geom.point_at(u, v);
            let n = geom.normal_at(u, v).normalized()?;
            let f = (p - foot).dot(&n);
            worst = worst.max((p - foot).length());
            let row = [n.x, n.y, n.z];
            for i in 0..3 {
                jtf[i] += row[i] * f;
                for j in 0..3 {
                    jtj[i][j] += row[i] * row[j];
                }
            }
        }
        if worst <= pos_tol * 1e-3 {
            break;
        }
        let delta = solve3(jtj, [-jtf[0], -jtf[1], -jtf[2]])?;
        p = p + Vec3::new(delta[0], delta[1], delta[2]);
        if (p - start).length() > reach {
            return None;
        }
    }
    strips
        .iter()
        .zip(&hints)
        .all(|(geom, hint)| surface_distance(geom, &p, *hint) <= pos_tol)
        .then_some(p)
}

/// A marched intersection: its samples from `from` to `to`, with
/// their chord parameters.
pub(super) struct MarchedIntersection {
    pub(super) samples: Vec<Point3>,
    pub(super) params: Vec<f64>,
    /// The curve's declared band (at least the endpoints' recorded one).
    pub(super) band: f64,
}

/// Cap on a derived band, in units of `pos_tol` (ten linear
/// tolerances): just under the model's imprecision ceiling of a hundred
/// linear tolerances, so the cap scales with the model (an absolute
/// 9.9e-5 declined every fitted corner of a millimetre-tolerance part).
const DECLARED_ACCURACY_PER_POSITION: f64 = 9.9;

/// March the intersection of two surfaces from `from` to `to`.
///
/// `recorded` is the largest tolerance band recorded at the endpoints
/// (at least `pos_tol`). Fitted strips (G2 or variable-radius NURBS)
/// meet their rails only within their fit accuracy: measured 6.9e-5
/// off a G2 strip at an oblique corner, whose rail recorded 6.8e-5.
/// Endpoints on such geometry, whose recorded band exceeds `pos_tol`,
/// are accepted when their residual is sub-precision. The curve then
/// declares 1.5× that residual, capped under the Precision ceiling,
/// as its band. On exact geometry the endpoints must meet `pos_tol`.
/// Between the endpoints the curve is held to both surfaces.
pub(super) fn march_intersection(
    geom_a: &SurfaceGeometry,
    geom_b: &SurfaceGeometry,
    from: Point3,
    to: Point3,
    pos_tol: f64,
    recorded: f64,
) -> Result<MarchedIntersection, SeamReason> {
    let residual = [from, to]
        .iter()
        .map(|p| surface_distance(geom_a, p, None).max(surface_distance(geom_b, p, None)))
        .fold(0.0, f64::max);
    let cap = DECLARED_ACCURACY_PER_POSITION * pos_tol;
    let band = if residual <= recorded {
        recorded
    } else if recorded > pos_tol && residual <= cap {
        (1.5 * residual).min(cap).max(recorded)
    } else {
        return Err(SeamReason::AnchorsOffSeam);
    };
    let followed = crossing_between((geom_a, geom_b), [from, to], band, &Tolerance::default())
        .map_err(|_| SeamReason::MarchUnresolved)?
        .curve_3d;
    let (t0, t1) = followed.parameter_range();
    for count in sample_ladder(SEAM_SAMPLES) {
        let at = |k: usize| followed.point_at(t0 + (t1 - t0) * k as f64 / (count - 1) as f64);
        let mut samples: Vec<Point3> = (0..count).map(at).collect();
        if let [first, .., last] = samples.as_mut_slice() {
            (*first, *last) = (from, to);
        }
        let params = chord_params(&samples);
        let curve =
            interpolate_curve(&samples, &params, 3).map_err(|_| SeamReason::MarchUnresolved)?;
        let fits = params.windows(2).all(|w| {
            let q = curve.point_at(0.5 * (w[0] + w[1]));
            surface_distance(geom_a, &q, None) <= band && surface_distance(geom_b, &q, None) <= band
        });
        if fits {
            return Ok(MarchedIntersection {
                samples,
                params,
                band,
            });
        }
    }
    Err(SeamReason::MarchUnresolved)
}

/// The intersection's 3-D curve, from `from` to `to` (or reversed).
pub(super) fn intersection_curve(
    seam: &MarchedIntersection,
    reversed: bool,
) -> Result<CurveOnEdge, SeamReason> {
    let (pts, params) = oriented(seam, reversed);
    let curve = interpolate_curve(&pts, &params, 3).map_err(|_| SeamReason::MarchUnresolved)?;
    let (t0, t1) = curve.parameter_range();
    Ok(CurveOnEdge {
        geometry: CurveGeometry::Nurbs(curve),
        t_start: t0,
        t_end: t1,
    })
}

/// The intersection's pcurve in one chart, from `from` to `to` (or
/// reversed). `from_uv` is a trusted chart point at `from` (a
/// neighbouring edge's pcurve end), which seeds the chart branch.
pub(super) fn intersection_pcurve(
    geom: &SurfaceGeometry,
    seam: &MarchedIntersection,
    reversed: bool,
    from_uv: Option<(f64, f64)>,
) -> Result<Pcurve, SeamReason> {
    // Project from the `from` end so that the seed applies first.
    // Each projection is unwrapped onto its predecessor's period
    // branch (the seed's for the first). A projection may land on the
    // other side of a periodic chart's seam, as a mitre crossing does
    // when it sits on the u = 0 / 2π rail: measured 3.7e-3 pcurve
    // deviation from a 2π jump inside one seam.
    let (period_u, period_v) =
        popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(geom);
    let unwrap = |value: f64, near: f64, period: Option<f64>| match period {
        Some(t) if t > 0.0 => value - ((value - near) / t).round() * t,
        _ => value,
    };
    let mut uv: Vec<(f64, f64)> = Vec::with_capacity(seam.samples.len());
    let mut hint = from_uv;
    for p in &seam.samples {
        let (mut u, mut v) =
            project_seeded(geom, p, hint).ok_or(SeamReason::PcurveClosureFailed)?;
        if let Some((hu, hv)) = hint {
            u = unwrap(u, hu, period_u);
            v = unwrap(v, hv, period_v);
        }
        hint = Some((u, v));
        uv.push((u, v));
    }
    let (uv, params) = if reversed {
        (
            uv.into_iter().rev().collect::<Vec<_>>(),
            seam.params
                .iter()
                .rev()
                .map(|t| 1.0 - t)
                .collect::<Vec<_>>(),
        )
    } else {
        (uv, seam.params.clone())
    };
    chart_pcurve(&uv, &params).map_err(|_| SeamReason::PcurveClosureFailed)
}

fn oriented(seam: &MarchedIntersection, reversed: bool) -> (Vec<Point3>, Vec<f64>) {
    if reversed {
        (
            seam.samples.iter().rev().copied().collect(),
            seam.params.iter().rev().map(|t| 1.0 - t).collect(),
        )
    } else {
        (seam.samples.clone(), seam.params.clone())
    }
}

/// Cramer's rule for a 3×3 system, `None` when it is singular.
pub(super) fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    let scale = a.iter().flatten().fold(0.0_f64, |s, v| s.max(v.abs()));
    if d.abs() <= 1e-12 * scale.powi(3).max(f64::MIN_POSITIVE) {
        return None;
    }
    let mut x = [0.0; 3];
    for (k, xk) in x.iter_mut().enumerate() {
        let mut m = a;
        for row in 0..3 {
            m[row][k] = b[row];
        }
        *xk = det(m) / d;
    }
    Some(x)
}

#[cfg(test)]
#[path = "surface_pair_march_tests.rs"]
mod tests;
