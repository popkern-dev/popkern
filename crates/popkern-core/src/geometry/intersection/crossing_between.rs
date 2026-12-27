//! The curve two surfaces cross in, from one known place of it to another.
//!
//! A connector between two vertices, or a seam between two blends, is asked
//! for by its ends. The one marcher follows it from between them, one way to
//! each: an end may be a place where the surfaces are tangent, and no curve
//! sets out from there.

use super::degeneracy::RobustDegeneracyHandler;
use super::marching::marching_rules::{Holds, Rules, Until};
use super::marching::{MarchSample, follow};
use super::surface_surface_through::curve_through;
use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::curve_account::EDGE_TO_EDGE;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// Where along the chord the curve is first looked for, its middle first.
const LOOKED_FOR_AT: [f64; 5] = [0.5, 0.375, 0.625, 0.25, 0.75];

/// Why no curve was followed from one place to the other.
#[derive(Debug, thiserror::Error)]
pub enum NotBetween {
    /// The two places are one.
    #[error("the two places are one")]
    OnePlace,
    /// The surfaces cross nowhere found between the two places.
    #[error("no crossing was found between the two places")]
    NoneFound,
    /// The curve goes by a place it was to pass.
    #[error("the curve ends {off:e} from {place:?}")]
    Misses {
        /// The place.
        place: Point3,
        /// How far from it the curve ends.
        off: f64,
    },
    /// No curve goes through what was followed.
    #[error(transparent)]
    NoCurve(#[from] CoreError),
}

/// How far from the curve a place within `within` of both surfaces may be:
/// farther, the smaller the angle they cross at there, and where they are
/// tangent as far as surfaces bent like the curve is long take to part.
/// The place is a miss where it is not that near to both.
fn reach_of(
    surfaces: [&SurfaceGeometry; 2],
    place: Point3,
    (within, whole): (f64, f64),
) -> Result<f64, NotBetween> {
    let missed = |off: f64| NotBetween::Misses { place, off };
    let mut normals = [None; 2];
    for (surface, normal) in surfaces.into_iter().zip(&mut normals) {
        let foot = surface.closest_point(&place);
        let (u, v) = foot.ok_or(missed(f64::INFINITY))?;
        let off = surface.point_at(u, v).distance_to(&place);
        if off > within {
            return Err(missed(off));
        }
        *normal = surface.normal_at(u, v).normalized();
    }
    let tangent = (within * whole).sqrt().max(within);
    Ok(match normals {
        [Some(a), Some(b)] => {
            let sine = a.cross(&b).length();
            (within / sine.max(f64::MIN_POSITIVE)).min(tangent)
        }
        // At a pole or a tip there is no angle to read.
        _ => tangent,
    })
}

/// The curve `first` and `second` cross in between two places, each within
/// `within` of both surfaces: held to both within the tolerance, and ending
/// at its own points nearest the places. Those may be farther off than
/// `within` where the surfaces cross at a small angle: a point 1e-7 off two
/// strips meeting at one in fifty is 4e-6 from their seam.
pub fn crossing_between(
    (first, second): (&SurfaceGeometry, &SurfaceGeometry),
    [from, to]: [Point3; 2],
    within: f64,
    tolerance: &Tolerance,
) -> Result<CurveOnSurface, NotBetween> {
    let surfaces = (first, second);
    let whole = to - from;
    if whole.length() <= tolerance.linear() {
        return Err(NotBetween::OnePlace);
    }
    let along = whole * (1.0 / whole.length());
    let on_curve = |share: f64| -> Option<MarchSample> {
        let place = from + whole * share;
        let ((u1, v1), (u2, v2)) = (first.closest_point(&place)?, second.closest_point(&place)?);
        let guess = MarchSample {
            u1,
            v1,
            u2,
            v2,
            point: first.point_at(u1, v1),
        };
        let found = Holds::Crossing.solve(surfaces, &guess, (&place, &along), tolerance)?;
        // Another branch may lie in the same plane, far off.
        (found.point.distance_to(&place) <= whole.length()).then_some(found)
    };
    let start = LOOKED_FOR_AT.into_iter().find_map(on_curve);
    let start = start.ok_or(NotBetween::NoneFound)?;
    let facing = Holds::Crossing.heading(surfaces, &start, (1.0, None));
    let facing = facing.ok_or(NotBetween::NoneFound)?.along;
    let onward = if facing.dot(&along) < 0.0 { -1.0 } else { 1.0 };
    let windows = [first, second].map(SurfaceEval::parameter_range);
    let toward = |place: Point3, sign: f64| {
        let within = within.max(tolerance.linear());
        let within = reach_of([first, second], place, (within, whole.length()))?;
        let rules = Rules {
            until: Until::At { place, within },
            ..Rules::crossing(&RobustDegeneracyHandler)
        };
        let ((s1, w1), (s2, w2)) = ((first, windows[0]), (second, windows[1]));
        let (samples, _) = follow((s1, w1), (s2, w2), (&start, sign), tolerance, &rules);
        let last = samples.last().ok_or(NotBetween::NoneFound)?;
        let off = last.point.distance_to(&place);
        if off <= within {
            Ok(samples)
        } else {
            Err(NotBetween::Misses { place, off })
        }
    };
    let mut samples = toward(from, -onward)?;
    samples.reverse();
    samples.extend(toward(to, onward)?.into_iter().skip(1));
    let linear = tolerance.linear();
    Ok(curve_through(
        surfaces,
        &samples,
        (false, EDGE_TO_EDGE),
        linear,
    )?)
}

#[cfg(test)]
#[path = "crossing_between_tests.rs"]
mod tests;
