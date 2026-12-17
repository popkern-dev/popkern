//! Curve helpers of the face blend: the polyline fit of a rail and the
//! radius law along it (split from `face_blend.rs` for the file budget).

use crate::contact::ContactSolution;
use crate::error::BlendError;
use popkern_core::geometry::{NurbsCurve, Point3, Vec3};
use popkern_core::tolerance::Tolerance;

/// Fit helper shared with the sheet builder.
pub(crate) fn polyline_nurbs(points: &[Point3]) -> Result<NurbsCurve, String> {
    crate::center_curve::fit_nurbs_through_points(points)
}

/// PK-162: re-solve every marched station at its linear-law radius.
/// The spine stations (centres and plane normals) come from the
/// constant-radius probe march; each station's contact pair shifts
/// within its own station plane as the radius changes. Failing END
/// stations shrink the span (the larger radius exits the trim
/// earlier); a failing INTERIOR station declines the whole law.
/// Station re-solve callback: seeds, spine point, plane normal,
/// radius.
type StationSolve<'a> =
    &'a dyn Fn((f64, f64), (f64, f64), Point3, Vec3, f64) -> Result<ContactSolution, String>;

pub(crate) fn apply_radius_law(
    chain: &[ContactSolution],
    r_start: f64,
    r_end: f64,
    march_tangent: &dyn Fn((f64, f64), (f64, f64)) -> Option<Vec3>,
    solve_r: StationSolve<'_>,
    _tolerance: &Tolerance,
) -> Result<Vec<ContactSolution>, BlendError> {
    // Arc-length stations along the centre polyline.
    let mut acc = vec![0.0_f64];
    for w in chain.windows(2) {
        let d = w[1].center.distance_to(&w[0].center);
        acc.push(acc.last().copied().unwrap_or(0.0) + d.max(1e-15));
    }
    let total = *acc.last().unwrap_or(&1.0);
    let mut out: Vec<Option<ContactSolution>> = Vec::with_capacity(chain.len());
    for (i, sol) in chain.iter().enumerate() {
        let t = acc[i] / total;
        let r = r_start + (r_end - r_start) * t;
        let Some(tangent) = march_tangent(sol.uv0, sol.uv1) else {
            out.push(None);
            continue;
        };
        out.push(solve_r(sol.uv0, sol.uv1, sol.center, tangent, r).ok());
    }
    // Trim failing ends; decline on interior holes.
    let first_ok = out.iter().position(|s| s.is_some());
    let last_ok = out.iter().rposition(|s| s.is_some());
    let (Some(lo), Some(hi)) = (first_ok, last_ok) else {
        return Err(BlendError::InvalidParameter {
            parameter: "radius_end".into(),
            value: format!("{r_end}"),
            reason: "no station admits the law radius".into(),
        });
    };
    let mut resolved = Vec::with_capacity(hi - lo + 1);
    for slot in out.into_iter().take(hi + 1).skip(lo) {
        match slot {
            Some(s) => resolved.push(s),
            None => {
                return Err(BlendError::InvalidParameter {
                    parameter: "radius_end".into(),
                    value: format!("{r_end}"),
                    reason: "law radius failed at an interior spine station".into(),
                });
            }
        }
    }
    if resolved.len() < 2 {
        return Err(BlendError::InvalidParameter {
            parameter: "radius_end".into(),
            value: format!("{r_end}"),
            reason: "law march produced fewer than two sections".into(),
        });
    }
    Ok(resolved)
}
