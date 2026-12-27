//! A curve two surfaces are tangent along, followed from one of its
//! contacts (tangency design §4.8, W3c): they meet in no crossing there (an
//! analytic arm is silent on a tangency), and contact discovery finds points
//! of it, each classified `TangentCurve`. The one marcher follows it, held
//! to the touch's own equations (`marching_touch`), until the surfaces part,
//! a window ends, or it is back at its start.

use super::contact_classify::ContactScale;
use super::contact_discovery::SurfaceContact;
use super::degeneracy::DefaultDegeneracyHandler;
use super::marching::marching_rules::{Holds, Rules, Until};
use super::marching::{MarchEnd, MarchSample, march_both_ways};
use super::surface_surface_typed::SurfaceWindow;
use crate::geometry::Point3;
use crate::geometry::curve::CurveEval;
use crate::geometry::curve_account::CurveEnd;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::intersection::surface_surface_through::curve_along_touch;
use crate::tolerance::Tolerance;

/// A tangent curve as followed.
#[derive(Debug, Clone)]
pub struct TangentTrace {
    /// The curve, on both surfaces.
    pub curve: CurveOnSurface,
    /// Points of it in order, no farther apart than the step asked for; a
    /// closed curve's first is not repeated.
    pub points: Vec<Point3>,
    /// Whether the curve closes.
    pub closed: bool,
}

/// The curve through `seed` (a contact of `s1` over `w1` with `s2` over
/// `w2`, classified `TangentCurve`), with points no farther apart than
/// `step` along it. `None` when the seed is not on a tangent curve.
pub fn trace_tangent_curve(
    (s1, w1): SurfaceWindow<'_>,
    (s2, w2): SurfaceWindow<'_>,
    seed: &SurfaceContact,
    scale: ContactScale,
    step: f64,
) -> Option<TangentTrace> {
    if !seed.classification.kind.is_tangent_curve() {
        return None;
    }
    let tolerance = Tolerance::default().with_linear(scale.linear);
    let holds = Holds::Touching {
        reach: tolerance.linear_reach(),
    };
    let rules = Rules {
        holds,
        until: Until::Round,
        handler: &DefaultDegeneracyHandler,
    };
    let start = MarchSample {
        u1: seed.uv1.0,
        v1: seed.uv1.1,
        u2: seed.uv2.0,
        v2: seed.uv2.1,
        point: seed.point,
    };
    let ((u1, v1), (u2, v2)) = (w1, w2);
    let followed = march_both_ways(s1, u1, v1, s2, u2, v2, &start, &tolerance, &rules);
    let end = |end: MarchEnd| match end {
        MarchEnd::Closed => CurveEnd::Closed,
        MarchEnd::Left | MarchEnd::Arrived => CurveEnd::SurfaceEdge,
        MarchEnd::Node | MarchEnd::Touch => CurveEnd::TangentPoint,
        MarchEnd::Stopped(why) => CurveEnd::Stopped(why),
    };
    let ends = (followed.is_closed, followed.ends.map(end));
    let curve = curve_along_touch((s1, s2), holds, &followed.samples, ends)?;
    let points = points_along(&curve, step);
    Some(TangentTrace {
        curve,
        points,
        closed: followed.is_closed,
    })
}

/// Points of `curve` in order, each of its spans cut so that no two are
/// farther apart than about `step`.
fn points_along(curve: &CurveOnSurface, step: f64) -> Vec<Point3> {
    let mut knots = curve.curve_3d.knots.clone();
    knots.dedup();
    let mut points = Vec::new();
    for w in knots.windows(2) {
        let at = |f: f64| curve.curve_3d.point_at(w[0] + (w[1] - w[0]) * f);
        let long = at(0.0).distance_to(&at(0.5)) + at(0.5).distance_to(&at(1.0));
        let pieces = (long / step).ceil().max(1.0) as usize;
        points.extend((0..pieces).map(|k| at(k as f64 / pieces as f64)));
    }
    if !curve.is_closed {
        let (_, end) = curve.curve_3d.parameter_range();
        points.push(curve.curve_3d.point_at(end));
    }
    points
}

#[cfg(test)]
#[path = "contact_trace_tests.rs"]
mod tests;
