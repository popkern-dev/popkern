//! Where the faces about an edge lie a way off it, and where they end.

use super::RadialFrame;
use crate::geometry::surface::SurfaceEval;
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;

/// Places an edge is read at to see whether it crosses a way.
pub const EDGE_STATIONS: usize = 32;

/// Where the way from `p` along `d`, square to the edge tangent `t`, meets
/// `edge`, points along another edge of the face: the distance to it.
///
/// A lens thinner than the tolerance is looked past where the faces about
/// its edge run on beyond it. Where its other side is an edge of theirs they
/// are only what lies within it, and beyond it they read as the other
/// branch's: two arms leaving a touch 3e-8 deep at most, both sides of the
/// dome between them read above the plane (corpus PW-V 10454).
pub fn crosses_ray(
    edge: impl IntoIterator<Item = Point3>,
    (p, t): (Point3, Vec3),
    d: Vec3,
) -> Option<f64> {
    let mut nearest: Option<f64> = None;
    let mut last: Option<(f64, f64)> = None;
    for q in edge {
        let way = q - p;
        let here = (way.dot(&t), way.dot(&d));
        if let Some((x, y)) = last
            && (x <= 0.0) != (here.0 <= 0.0)
        {
            let at = y + (here.1 - y) * (x / (x - here.0));
            if at > 0.0 {
                nearest = Some(nearest.map_or(at, |n| n.min(at)));
            }
        }
        last = Some(here);
    }
    nearest
}

/// The signed angle, in (-π, π], of `f`'s face a distance `dist` along
/// its first-order ray from `p`, measured from that ray about `t`.
///
/// From the face's own point under `p`, not from `p`: beside a touch the
/// edge lies up to the tolerance off its faces, and over a probe as short
/// as the lens there that is more than the angle between them (corpus PW-V
/// 10454: 5e-9 off over 1e-6, both sides of a dome read above the plane).
pub(super) fn probe_angle(f: &RadialFrame<'_>, (p, t): (Point3, Vec3), dist: f64) -> Option<f64> {
    let foot = f.surface.point_at(f.uv.0, f.uv.1);
    let target = p + f.d * dist;
    let q = crate::geometry::uv_projection::project_point_to_uv_near(
        f.surface, &target, f.uv.0, f.uv.1,
    )
    .or_else(|| f.surface.closest_point(&target))
    .map(|(u, v)| f.surface.point_at(u, v))?;
    let w = q - foot;
    let w = w - t * w.dot(&t);
    Some(
        w.normalized()
            .map_or(0.0, |w| f.d.cross(&w).dot(&t).patan2(f.d.dot(&w))),
    )
}

#[cfg(test)]
#[path = "face_end_tests.rs"]
mod tests;
