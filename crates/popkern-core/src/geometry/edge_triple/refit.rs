//! Refit an analytic dispatch's triple to the resolution (FD3 S3).
//!
//! The trig dispatchers fit their fitted curves (a 3-D quartic, a pcurve
//! on a sphere or cone) from a fixed 33 samples. At the metre kernel's
//! 1e-8 a unit-scale arc fitted that way lands 1-2e-8 off (the verify's
//! `PositionalInvariantBroken`), so a triple whose verify fails is built
//! again here, once, to the resolution: the 3-D curve, when it is off
//! either surface, resampled at doubling counts with every sample
//! polished onto both surfaces ([`project_point_to_surface_pair`]) until
//! a degree-5 fit holds its midpoints on the curve within half the
//! tolerance; then both pcurves fitted as the chart images of that curve
//! ([`fit_chart_pcurve`], adaptive, co-parameterised). One mechanism for
//! every dispatcher, rather than a sample count per site. `None` keeps
//! the dispatcher's verify failure as the answer.

use crate::geometry::Point3;
use crate::geometry::chart_pcurve::fit_chart_pcurve;
use crate::geometry::curve::{CurveEval, CurveGeometry};
use crate::geometry::edge_triple::types::{EdgeTriple, ParameterMap};
use crate::geometry::intersection::project_point_to_surface_pair;
use crate::geometry::pcurve::Pcurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// Most samples the 3-D refit takes before it declines.
const MOST_SAMPLES: usize = 1025;

/// `triple` refitted to the linear tolerance, or `None` when it cannot
/// be (an affine parameter map, a polish that fails, a fit that
/// does not converge within [`MOST_SAMPLES`]).
pub(crate) fn refit_to_resolution(
    triple: &EdgeTriple,
    surf_a: &SurfaceGeometry,
    surf_b: &SurfaceGeometry,
    tol: &Tolerance,
) -> Option<EdgeTriple> {
    // Both maps read one parameter for all three curves; the refit's
    // pcurves are co-parameterised by construction (the identity), with
    // knots of their own.
    if !matches!(
        triple.parameter_map,
        ParameterMap::Identity | ParameterMap::SharedKnots
    ) || triple.t_end <= triple.t_start
    {
        return None;
    }
    let range = (triple.t_start, triple.t_end);
    let polish = |p: &Point3| project_point_to_surface_pair(surf_a, surf_b, p, tol).map(|q| q.0);
    let off = |c: &dyn CurveEval, t: f64| -> Option<f64> {
        let p = c.point_at(t);
        Some(polish(&p)?.distance_to(&p))
    };
    let stations =
        |n: usize| (0..n).map(move |i| range.0 + (range.1 - range.0) * i as f64 / (n - 1) as f64);
    let on_curve = |c: &dyn CurveEval| -> Option<bool> {
        for t in stations(129) {
            if off(c, t)? > tol.linear() / 2.0 {
                return Some(false);
            }
        }
        Some(true)
    };
    let curve_3d = if on_curve(&triple.curve_3d)? {
        triple.curve_3d.clone()
    } else {
        let mut n = 65;
        loop {
            let params: Vec<f64> = stations(n).collect();
            let points = params
                .iter()
                .map(|&t| polish(&triple.curve_3d.point_at(t)))
                .collect::<Option<Vec<_>>>()?;
            let fit = crate::geometry::fitting::fit_curve(&points, &params, 5, n).ok()?;
            let mids_hold = params
                .windows(2)
                .all(|w| off(&fit, 0.5 * (w[0] + w[1])).is_some_and(|d| d <= tol.linear() / 2.0));
            if mids_hold {
                break CurveGeometry::Nurbs(fit);
            }
            if n >= MOST_SAMPLES {
                return None;
            }
            n = 2 * n - 1;
        }
    };
    let pcurve = |surf: &SurfaceGeometry| {
        fit_chart_pcurve(surf, &curve_3d, range, tol).map(Pcurve::from_nurbs)
    };
    Some(EdgeTriple {
        pcurve_a: pcurve(surf_a)?,
        pcurve_b: pcurve(surf_b)?,
        curve_3d,
        parameter_map: ParameterMap::Identity,
        ..triple.clone()
    })
}
