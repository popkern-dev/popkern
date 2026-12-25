//! A converged sample of a march, brought onto the curve itself.

use super::MarchSample;
use super::marching_linalg::solve_4x4;
use super::marching_space::solved_in_space;
use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// The part of the linear tolerance a settled solve still moves by.
pub(crate) const SETTLED: f64 = 1.0 / 256.0;

/// `sample`, converged to the linear tolerance, brought onto the curve: by
/// Newton steps in the plane across the trace through it (`along` its
/// direction there), as long as they bring the surfaces closer together,
/// until one moves it by a small part of `linear`. The acceptance bounds
/// the gap between the surfaces, not the distance from their curve:
/// crossing at an angle of sine `s`, a point 1e-8 off one surface is
/// 1e-8 / s from the curve along the other. Records so far off passed
/// beside a ball's seam crossings, which were never paves, and the ball's
/// face kept a seam joined to nothing (generated corpus SQ-X 13520,
/// PK-1397); and a span is measured against the curve far finer than the
/// tolerance (`marching_span`), so its ends must stand on it. Where the
/// charts do not settle it beside a pole it is solved in space.
pub(crate) fn settled(
    (surface1, surface2): (&SurfaceGeometry, &SurfaceGeometry),
    sample: MarchSample,
    along: &Vec3,
    linear: f64,
) -> MarchSample {
    const MOST_STEPS: usize = 4;
    let gap = |s: &MarchSample| s.point - surface2.point_at(s.u2, s.v2);
    let plane = sample.point;
    let mut at = sample;
    let mut f = gap(&at);
    for _ in 0..MOST_STEPS {
        let (s1u, s1v) = surface1.first_partials(at.u1, at.v1);
        let (s2u, s2v) = surface2.first_partials(at.u2, at.v2);
        let j = [
            [s1u.x, s1v.x, -s2u.x, -s2v.x],
            [s1u.y, s1v.y, -s2u.y, -s2v.y],
            [s1u.z, s1v.z, -s2u.z, -s2v.z],
            [along.dot(&s1u), along.dot(&s1v), 0.0, 0.0],
        ];
        let Some(d) = solve_4x4(j, [f.x, f.y, f.z, (at.point - plane).dot(along)]) else {
            break;
        };
        let (u1, v1) = (at.u1 - d[0], at.v1 - d[1]);
        let next = MarchSample {
            u1,
            v1,
            u2: at.u2 - d[2],
            v2: at.v2 - d[3],
            point: surface1.point_at(u1, v1),
        };
        let apart = gap(&next);
        if apart.length() >= f.length() {
            break;
        }
        let moved = next.point.distance_to(&at.point);
        (at, f) = (next, apart);
        if moved <= SETTLED * linear {
            return at;
        }
    }
    // Beside a pole a step turns the chart within itself and parts the
    // surfaces: a seed 1.5e-3 from a ball's pole stayed 3e-6 off the curve
    // and no step from it held (BW-V 15096).
    let from = ((at.u1, at.v1), (at.u2, at.v2));
    solved_in_space((surface1, surface2), from, &plane, along, linear)
        .filter(|s| gap(s).length() <= f.length().max(SETTLED * linear))
        .unwrap_or(at)
}
