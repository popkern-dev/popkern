//! A march's solve beside a chart's pole, worked in space.
//!
//! The charts' own solve steps in parameters, and beside a pole one of them
//! turns through the whole chart within the step: it converged only from a
//! start already on the curve, so a loop round a ball's pole was a touch to
//! the march from anywhere else (one 1e-5 deep and 7e-3 across, from half
//! way out). The surfaces themselves are smooth there. Each is read by its
//! tangent plane at the foot of the point reached, and the next point is
//! where the two planes meet the one across the step.

use super::MarchSample;
use super::march_periods;
use super::marching_settle::SETTLED;
use crate::geometry::chart::jacobian::{reached_from, turns_within_a_step};
use crate::geometry::chart::unit_normal;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv_near;
use crate::geometry::{Point3, Vec3};

/// Points tried. A shallow loop's solve from near its middle first goes far
/// past it, and halves its way back.
const MOST_POINTS: usize = 40;

/// The foot of `point` on `s` from `near`, on `near`'s own copy of a
/// periodic chart, and with its free parameter at a pole.
pub(crate) fn foot(
    s: &SurfaceGeometry,
    point: &Point3,
    near: (f64, f64),
    periods: (Option<f64>, Option<f64>),
) -> Option<(f64, f64)> {
    let image = |x: f64, near: f64, period: Option<f64>| match period {
        Some(p) => x - ((x - near) / p).round() * p,
        None => x,
    };
    let found = project_point_to_uv_near(s, point, near.0, near.1)?;
    let (u, v) = reached_from(s, found, near);
    Some((image(u, near.0, periods.0), image(v, near.1, periods.1)))
}

/// The point of both surfaces in the plane through `target` across `along`,
/// from `uv1` and `uv2`. `None` where neither stands beside a pole.
pub(super) fn solved_in_space(
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    (uv1, uv2): ((f64, f64), (f64, f64)),
    target: &Point3,
    along: &Vec3,
    linear: f64,
) -> Option<MarchSample> {
    if !turns_within_a_step(s1, uv1) && !turns_within_a_step(s2, uv2) {
        return None;
    }
    let along = along.normalized()?;
    let [periods1, periods2] = march_periods(s1, s2);
    let (mut uv1, mut uv2) = (uv1, uv2);
    let mut at = *target;
    for _ in 0..MOST_POINTS {
        uv1 = foot(s1, &at, uv1, periods1)?;
        uv2 = foot(s2, &at, uv2, periods2)?;
        let (p1, p2) = (s1.point_at(uv1.0, uv1.1), s2.point_at(uv2.0, uv2.1));
        let (n1, n2) = (unit_normal(s1, uv1)?, unit_normal(s2, uv2)?);
        // The planes' common point, from `at`.
        let (c1, c2, c3) = (n2.cross(&along), along.cross(&n1), n1.cross(&n2));
        let volume = n1.dot(&c1);
        if volume.abs() <= f64::EPSILON {
            return None;
        }
        let reach = |p: Point3, n: &Vec3| (p - at).dot(n);
        let by = (c1 * reach(p1, &n1) + c2 * reach(p2, &n2) + c3 * reach(*target, &along))
            * (1.0 / volume);
        if by.length() <= SETTLED * linear {
            return (p1.distance_to(&p2) <= linear).then_some(MarchSample {
                u1: uv1.0,
                v1: uv1.1,
                u2: uv2.0,
                v2: uv2.1,
                point: p1,
            });
        }
        at = at + by;
    }
    None
}
