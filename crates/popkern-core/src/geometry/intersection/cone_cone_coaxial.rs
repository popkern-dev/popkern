//! Two cones about one axis, their tips apart: exact circles about it.
//!
//! In the half plane through the axis each cone is two rays out of its tip.
//! A ray of one meets a ray of the other at one height or, where they run
//! side by side, nowhere.

use super::circle_of_revolution::circle_curve_on;
use super::surface_surface::SurfaceSurfaceIntersection;
use super::surface_surface_typed::SurfaceWindow;
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

/// The circles two cones share, within both windows. `None` where they are
/// not about one axis, or where they are one cone or too near it to say.
pub(crate) fn try_cone_cone_coaxial(
    (s1, w1): SurfaceWindow<'_>,
    (s2, w2): SurfaceWindow<'_>,
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let (
        SurfaceGeometry::Cone {
            apex: p1,
            axis: a1,
            half_angle: h1,
        },
        SurfaceGeometry::Cone {
            apex: p2,
            axis: a2,
            half_angle: h2,
        },
    ) = (s1, s2)
    else {
        return None;
    };
    let lin = tolerance.linear();
    let (a, b) = (a1.normalized()?, a2.normalized()?);
    let apart = *p2 - *p1;
    let up = apart.dot(&a);
    let sense = a.dot(&b).signum();
    // Taking the two for one axis moves no point of either window by more
    // than the tolerance.
    let far = [w1.1.0, w1.1.1, w2.1.0, w2.1.1]
        .iter()
        .fold(up.abs(), |m, v| m.max(v.abs()));
    if (apart - a * up).length() > lin || a.cross(&b).length() * far > lin || up.abs() <= lin {
        return None;
    }
    let (t1, t2) = (h1.ptan(), h2.ptan());
    let mut out = Vec::new();
    // Heights z over the first tip where t1·z = ±t2·(z − up), so where the
    // radii are one: past both tips, or between them.
    for side in [1.0, -1.0] {
        let steep = t1 - side * t2;
        if steep.abs() <= tolerance.angular() {
            // Side by side: they part by the tips' distance, or are too
            // near to say.
            if up.abs() * h1.psin().abs().min(h2.psin().abs()) <= 2.0 * lin {
                return None;
            }
            continue;
        }
        let z = -side * t2 * up / steep;
        let radius = (t1 * z).abs();
        let rows = (z, sense * (z - up));
        let within = |v: f64, (lo, hi): (f64, f64)| v >= lo.min(hi) - lin && v <= lo.max(hi) + lin;
        if radius <= lin || !within(rows.0, w1.1) || !within(rows.1, w2.1) {
            continue;
        }
        let (e1, e2) = orthonormal_basis(a);
        let curve = circle_curve_on(s1, w1, s2, w2, *p1 + a * z, e1, e2, radius, tolerance)?;
        out.push(SurfaceSurfaceIntersection::Curve(Box::new(curve)));
    }
    Some(out)
}
