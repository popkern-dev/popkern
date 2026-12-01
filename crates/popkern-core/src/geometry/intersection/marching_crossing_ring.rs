//! Departures from a tangent crossing read on a ring (W3c, PK-1311).
//!
//! A branch half leaving a crossing is seeded by projecting a point a
//! little past the crossing's zone along the branch's tangent onto the
//! intersection. Where the relative curvature is small in one direction
//! the zone is wide and the branches bend away from their tangents within
//! it: a ball crossing a NURBS sheet tangentially, its zone 1.2e-2, the
//! two branch halves on one side bent so far within 2.4e-2 that the plane
//! square to each tangent there met no intersection near it. Newton gave
//! out, those halves were never marched, the trace through the crossing
//! was one lobe of its figure eight, and A − B served a body where the
//! two lobes pinch (scene 833).
//!
//! Here the halves are read where they cross a ring round the crossing in
//! its tangent plane, at the departures' distance: the ring's points are
//! projected onto the first surface and the sign of their distance from
//! the second changes at each branch half, however it bends inside the
//! ring. Each sign change is bisected and taken as a seed where it lies
//! on both surfaces within the tolerance.

use super::MarchSample;
use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv_near;
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

/// Stations round the ring.
const RING_STATIONS: usize = 128;
/// Bisection steps locating a sign change on the ring.
const RING_BISECTIONS: usize = 48;

/// Seeds where the intersection crosses the ring of radius `out` round
/// the crossing `at` in its tangent plane, the first one at angle zero
/// along `toward` (any vector off the normal).
pub(super) fn ring_departures(
    s1: &SurfaceGeometry,
    s2: &SurfaceGeometry,
    at: &MarchSample,
    toward: Vec3,
    out: f64,
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    let Some(n) = s1.normal_at(at.u1, at.v1).normalized() else {
        return Vec::new();
    };
    let Some(e1) = (toward - n * toward.dot(&n)).normalized() else {
        return Vec::new();
    };
    let e2 = n.cross(&e1);
    let station = |theta: f64| -> Option<(f64, MarchSample)> {
        let target = at.point + (e1 * theta.pcos() + e2 * theta.psin()) * out;
        let (u1, v1) = project_point_to_uv_near(s1, &target, at.u1, at.v1)?;
        let point = s1.point_at(u1, v1);
        let (u2, v2) = project_point_to_uv_near(s2, &point, at.u2, at.v2)?;
        let gap = (point - s2.point_at(u2, v2)).dot(&s2.normal_at(u2, v2).normalized()?);
        Some((
            gap,
            MarchSample {
                u1,
                v1,
                u2,
                v2,
                point,
            },
        ))
    };
    let step = std::f64::consts::TAU / RING_STATIONS as f64;
    let mut seeds = Vec::new();
    let mut prev = station(0.0);
    for k in 1..=RING_STATIONS {
        let theta = step * k as f64;
        let cur = station(theta);
        if let (Some((ga, _)), Some((gb, _))) = (&prev, &cur)
            && ga.signum() != gb.signum()
            && let Some(seed) = bisect(&station, (theta - step, *ga), theta, tolerance)
        {
            seeds.push(seed);
        }
        prev = cur;
    }
    seeds
}

/// The sign change of the ring's gap between angles `a` (gap `ga`) and
/// `b`, bisected; the station there where it lies on both surfaces
/// within the tolerance.
fn bisect(
    station: &impl Fn(f64) -> Option<(f64, MarchSample)>,
    (mut a, ga): (f64, f64),
    mut b: f64,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    for _ in 0..RING_BISECTIONS {
        let m = 0.5 * (a + b);
        let (gm, _) = station(m)?;
        if gm.signum() == ga.signum() {
            a = m;
        } else {
            b = m;
        }
    }
    let (gap, sample) = station(0.5 * (a + b))?;
    tolerance.within_linear(gap.abs()).then_some(sample)
}

#[cfg(test)]
#[path = "marching_crossing_ring_tests.rs"]
mod tests;
