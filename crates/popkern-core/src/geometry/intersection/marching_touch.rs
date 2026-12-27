//! A curve two surfaces are tangent along: its direction, and its points.
//!
//! Across it their gap is least (or most), so its slope there is zero; that
//! is the equation solved, by Newton with the gap's bend, and never a least
//! value of the gap itself, which is flat.

use super::MarchSample;
use super::marching_settle::SETTLED;
use super::marching_span::{Heading, velocity_on};
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv_near;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

/// Newton steps one point takes at most.
const MOST_STEPS: usize = 24;
/// The part of a touch's greater bend the lesser may be, for the greater to
/// say which way is across.
const FLATTER: f64 = 0.5;

/// How `s` bends at `uv` between the tangent directions `a` and `b`, its
/// height read along `n`.
fn bend(s: &SurfaceGeometry, (u, v): (f64, f64), n: &Vec3, (a, b): (&Vec3, &Vec3)) -> Option<f64> {
    let partials = s.first_partials(u, v);
    let ((au, av), (bu, bv)) = (velocity_on(s, partials, a)?, velocity_on(s, partials, b)?);
    let form = s.second_partial_uu(u, v).dot(n) * au * bu
        + s.second_partial_uv(u, v).dot(n) * (au * bv + av * bu)
        + s.second_partial_vv(u, v).dot(n) * av * bv;
    form.is_finite().then_some(form)
}

/// The heading of the curve the surfaces touch along at `sample`: the way
/// their gap bends least. Toward `along` where that is given, else one of
/// the two ways, the same for each `sign`. `None` where they bend apart
/// both ways, or neither: a point, or one place.
pub(super) fn touch_heading(
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    sample: &MarchSample,
    (sign, along): (f64, Option<&Vec3>),
) -> Option<Heading> {
    let n = s1.normal_at(sample.u1, sample.v1).normalized()?;
    let (x, y) = orthonormal_basis(n);
    let apart = |a: &Vec3, b: &Vec3| {
        Some(
            bend(s1, (sample.u1, sample.v1), &n, (a, b))?
                - bend(s2, (sample.u2, sample.v2), &n, (a, b))?,
        )
    };
    let (xx, xy, yy) = (apart(&x, &x)?, apart(&x, &y)?, apart(&y, &y)?);
    let (mean, half) = (0.5 * (xx + yy), 0.5 * (xx - yy));
    let size = half.phypot(xy);
    // The directions of the greater and the lesser bend, by size.
    if mean.abs() + size <= 0.0 || (mean.abs() - size).abs() > FLATTER * (mean.abs() + size) {
        return None;
    }
    let turn = 0.5 * (xy * mean.signum()).patan2(half * mean.signum());
    let across = x * turn.pcos() + y * turn.psin();
    let least = n.cross(&across).normalized()?;
    let way = match along {
        Some(d) if least.dot(d) < 0.0 => -1.0,
        Some(_) => 1.0,
        None => sign,
    };
    let least = least * way;
    Some(Heading {
        along: least,
        charts: [
            velocity_on(s1, s1.first_partials(sample.u1, sample.v1), &least),
            velocity_on(s2, s2.first_partials(sample.u2, sample.v2), &least),
        ],
    })
}

/// The touch's point in the plane through `target` across `along`, on the
/// first surface with its foot on the second, solved from `from`. `None`
/// where it is not found or the surfaces are further apart than `reach`.
pub(super) fn on_touch(
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    from: &MarchSample,
    (target, along): (&Point3, &Vec3),
    (linear, reach): (f64, f64),
) -> Option<MarchSample> {
    let (mut uv1, mut uv2) = ((from.u1, from.v1), (from.u2, from.v2));
    for _ in 0..MOST_STEPS {
        let p = s1.point_at(uv1.0, uv1.1);
        uv2 = near_copy(s2, project_point_to_uv_near(s2, &p, uv2.0, uv2.1)?, uv2);
        let (n1, n2) = (
            s1.normal_at(uv1.0, uv1.1).normalized()?,
            s2.normal_at(uv2.0, uv2.1).normalized()?,
        );
        let forward = (*along - n1 * along.dot(&n1)).normalized()?;
        let across = n1.cross(&forward);
        let pair = (&across, &across);
        let (b1, b2) = (bend(s1, uv1, &n2, pair)?, bend(s2, uv2, &n2, pair)?);
        let aside = -n2.dot(&across) / (b1 - b2);
        let ahead = (*target - p).dot(along) / forward.dot(along);
        let step = forward * ahead + across * aside;
        let length = step.length();
        if !length.is_finite() {
            return None;
        }
        if length <= SETTLED * linear {
            let gap = p.distance_to(&s2.point_at(uv2.0, uv2.1));
            return (gap <= reach).then_some(MarchSample {
                u1: uv1.0,
                v1: uv1.1,
                u2: uv2.0,
                v2: uv2.1,
                point: p,
            });
        }
        // No further at once than the surfaces hold one bend: half the
        // lesser radius across the touch.
        let most = from
            .point
            .distance_to(target)
            .max(0.5 / b1.abs().max(b2.abs()));
        let kept = (most / length).min(1.0);
        let (du, dv) = velocity_on(s1, s1.first_partials(uv1.0, uv1.1), &step)?;
        uv1 = (uv1.0 + kept * du, uv1.1 + kept * dv);
    }
    None
}

/// `uv` named by the periods of `s` nearest `to`.
fn near_copy(s: &SurfaceGeometry, uv: (f64, f64), to: (f64, f64)) -> (f64, f64) {
    use crate::geometry::chart::{ChartDescriptor, ops::aligned};
    aligned(&ChartDescriptor::of(s, &Tolerance::default()), uv, to)
}

#[cfg(test)]
#[path = "marching_touch_tests.rs"]
mod tests;
