//! How far along an operand edge a crossing with a face is placed: the
//! stretch of the edge within a candidate's radius of the face's
//! surface (G4).
//!
//! A curve crossing a surface at angle θ is fixed to the tolerance
//! across the edge but only to `radius / sin θ` along it; near tangency
//! that bound grows without limit, and the crossing zone was capped at
//! the growth cap (twenty tolerances). An edge grazing the other
//! operand's surface near a tangent crossing stays within the tolerance
//! of it over far more (measured: a cone's rim within 1e-6 of the other
//! cone over 2e-3 of arc, its edge-face hit and a record's end on it
//! 5.2e-4 apart, two vertices, and the loop broke there; corpus CC-V,
//! CT-V, CL-V, SW-V, QW-V). The stretch is measured instead: from the
//! candidate both ways along the edge while the edge stays within the
//! radius of the surface, doubling then bisecting, its farther end the
//! zone. For a transversal crossing it is `radius / sin θ` to first
//! order; at a tangency it is the touch's patch, bounded by
//! `sqrt(2 radius L)` with `L` the edge's extent (the patch of a touch
//! of relative curvature `1 / L`), so an edge lying in the surface
//! (an overlap, the common blocks' case) never joins its whole length.
//! Nor does the stretch reach past the middle between the nearest
//! edge-face crossing and the next: two arms of a crossing at a touch
//! close again a short way on, the edge in the face's band between
//! them, and a stretch spanning both joined the two crossings into one
//! vertex (measured: a cylinder's seam beside a touch crossing the
//! other cylinder at both arms, and a millimetre cone's lens 3.8e-5
//! long; the vertex's edges ended past its precision and validation
//! declined).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval, CurveGeometry};
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};

use super::candidates::{CandidateVertex, SourceKind};

/// Where the edge-face scan found an operand edge crossing a face of
/// the other operand: every edge-face hit among `cands`.
pub(super) fn edge_face_crossings(cands: &[CandidateVertex]) -> Vec<Point3> {
    cands
        .iter()
        .filter(|c| c.source == SourceKind::EdgeFaceHit)
        .map(|c| c.position)
        .collect()
}

/// How far from `at` a stretch may reach: to the middle between the
/// nearest of the edge-face `crossings` and the next one past it
/// (crossings within `radius` of the nearest are it), less `radius`;
/// infinite with fewer than two. Hits farther apart than their radii
/// are the scan's distinct crossings, whichever edges and faces carry
/// them: a crossing's own candidate is its nearest, so two crossings'
/// reaches never meet, and a record's end beside one reaches it but
/// not the next.
pub(super) fn between_crossings(crossings: &[Point3], at: &Point3, radius: f64) -> f64 {
    let mut near: Vec<(f64, Point3)> = crossings.iter().map(|x| (x.distance_to(at), *x)).collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    let Some(&(d1, first)) = near.first() else {
        return f64::INFINITY;
    };
    let Some(&(_, second)) = near.iter().find(|x| x.0 > d1 + radius) else {
        return f64::INFINITY;
    };
    let middle = first + (second - first) * 0.5;
    (middle.distance_to(at) - radius).max(0.0)
}

/// Doublings past the first step.
const DOUBLINGS: usize = 40;
/// Bisections of the stretch's end.
const BISECTIONS: usize = 12;

/// The half-length of the stretch of `curve` (parameter window
/// `window`) around `t` within `radius` of `surface`, bounded by the
/// touch patch of the edge's extent; `None` where the point itself is
/// past the radius.
pub(super) fn along_stretch(
    curve: &CurveGeometry,
    window: (f64, f64),
    t: f64,
    surface: &SurfaceGeometry,
    radius: f64,
) -> Option<f64> {
    let gap = |p: &Point3| {
        surface
            .closest_point(p)
            .map(|(u, v)| surface.point_at(u, v).distance_to(p))
    };
    let at = curve.point_at(t);
    if gap(&at)? > radius {
        return None;
    }
    let (lo, hi) = (window.0.min(window.1), window.0.max(window.1));
    let extent = curve.point_at(lo).distance_to(&curve.point_at(hi)).max(
        curve
            .point_at(0.5 * (lo + hi))
            .distance_to(&curve.point_at(lo)),
    );
    let limit = (2.0 * radius * extent).sqrt().max(radius);
    let speed = curve.derivative_at(t, 1).length();
    if !speed.is_finite() || speed <= 0.0 {
        return None;
    }
    let mut farthest = 0.0_f64;
    for dir in [-1.0, 1.0] {
        let reach_of = |dt: f64| -> Option<(f64, bool)> {
            let tt = (t + dir * dt).clamp(lo, hi);
            let p = curve.point_at(tt);
            Some((p.distance_to(&at), gap(&p)? <= radius))
        };
        // Doubling: the last step inside and the first outside.
        let mut inside = 0.0;
        let mut outside = None;
        let mut dt = radius / speed;
        for _ in 0..DOUBLINGS {
            let Some((d, within)) = reach_of(dt) else {
                break;
            };
            if !within {
                outside = Some(dt);
                break;
            }
            inside = dt;
            if d >= limit || t + dir * dt <= lo || t + dir * dt >= hi {
                break;
            }
            dt *= 2.0;
        }
        if let Some(mut out) = outside {
            for _ in 0..BISECTIONS {
                let mid = 0.5 * (inside + out);
                match reach_of(mid) {
                    Some((_, true)) => inside = mid,
                    _ => out = mid,
                }
            }
        }
        if let Some((d, _)) = reach_of(inside) {
            farthest = farthest.max(d);
        }
    }
    Some(farthest.min(limit))
}

#[cfg(test)]
#[path = "crossing_stretch_tests.rs"]
mod tests;
