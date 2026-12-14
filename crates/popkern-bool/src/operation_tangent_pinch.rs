//! Where a result must pinch, read from the operands (PK-1409).
//!
//! Two faces tangent at a point whose surfaces cross there (a saddle of
//! their gap: the contact classifier's `CrossingPoint`) open in two
//! pairs of opposite wedges, A's surface above B's in one pair and below
//! it in the other. Two wedges of material or of void meeting only at
//! the point are no manifold:
//!
//! - outward normals agreeing, `A - B` is the pair where A's surface is
//!   above B's (the union and the common are one sheet, the higher and
//!   the lower);
//! - outward normals opposed, the common is the pair where the materials
//!   overlap and the union leaves the other pair void (the differences
//!   are one sheet).
//!
//! So which results touch themselves there is known before any curve is
//! traced. Construction reads a contact from the topology it built, and a
//! traced arm lost beside the point takes the pinch with it: the result
//! kept one wedge of the two, or joined them past the point, and was
//! served as a manifold body. A result of such an operation holding no
//! contact at the point is therefore wrong, and declines naming it.
//!
//! The point is a pinch at the resolution only where all four wedges have
//! an inside: along each bisector of the branches, both ways, the surfaces
//! come a linear tolerance apart, with the signs of a crossing, while
//! both operands' skins are still the two surfaces (an edge between two
//! faces of one surface, a seam, does not end a skin). A wedge an edge
//! cuts off sooner is thinner than the tolerance wherever it lies (PK-1131):
//! material there has no inside and void there is closed, so the point
//! parts nothing (tier scenes 7698, 8853 and 3030: a wedge 0.13, 0.57 and
//! 0.88 tolerances thick where a rim ends it).

use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};
use popkern_core::validation::FaceUvContainment;

use super::contact_sides::outward;
use crate::error::{BoolOperation, ContactKind, NonManifoldContact};
use crate::parallel::ff_parallel::ff_parallel_contacts::FaceCrossing;

/// The step between the radii a wedge is read at.
const STEP: f64 = 1.25;

/// A point where the result must touch itself.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pinch {
    /// The operands' tangent crossing.
    pub point: Point3,
    /// Where the first of its wedges opens: a contact nearer is the pinch.
    pub radius: f64,
}

/// Where `op` on `a` and `b` must pinch, from their tangent `crossings`.
pub(crate) fn pinches(
    op: BoolOperation,
    (a, b): (&BRep, &BRep),
    crossings: &[FaceCrossing],
    tolerance: &Tolerance,
) -> Vec<Pinch> {
    if !enabled(Mechanism::TangentPinches) {
        return Vec::new();
    }
    let mut out: Vec<Pinch> = Vec::new();
    for c in crossings {
        if let Some(p) = pinch(op, (a, b), c, tolerance)
            && !out
                .iter()
                .any(|q| q.point.distance_to(&p.point) <= q.radius)
        {
            out.push(p);
        }
    }
    out
}

/// The pinch `op` makes of one crossing (module docs).
fn pinch(
    op: BoolOperation,
    (a, b): (&BRep, &BRep),
    c: &FaceCrossing,
    tolerance: &Tolerance,
) -> Option<Pinch> {
    let (na, _) = outward(a, c.face_a, c.uv_a)?;
    let (nb, _) = outward(b, c.face_b, c.uv_b)?;
    let agree = na.dot(&nb) > 0.0;
    if agree != (op == BoolOperation::Subtraction) {
        return None;
    }
    let (sa, sb) = (surface(a, c.face_a)?, surface(b, c.face_b)?);
    // B's height over A along A's outward normal, at `at`.
    let gap = |at: &Point3| -> Option<f64> {
        let height = |s: &SurfaceGeometry| {
            let (u, v) = s.closest_point(at)?;
            Some((s.point_at(u, v) - *at).dot(&na))
        };
        Some(height(sb)? - height(sa)?)
    };
    let reach = tolerance.linear_reach();
    let largest = size(a, c.point).min(size(b, c.point));
    // Where the wedge toward `d` opens, and which surface is above.
    let opens = |d: Vec3| -> Option<(f64, bool)> {
        let mut r = reach;
        while r <= largest {
            let at = c.point + d * r;
            if !on_skin(a, sa, &at) || !on_skin(b, sb, &at) {
                return None;
            }
            let g = gap(&at)?;
            if g.abs() > reach {
                return Some((r, g > 0.0));
            }
            r *= STEP;
        }
        None
    };
    let [p, q] = c.branches;
    let (x, y) = ((p + q).normalized()?, (p - q).normalized()?);
    let [x0, x1, y0, y1] = [opens(x)?, opens(-x)?, opens(y)?, opens(-y)?];
    (x0.1 == x1.1 && y0.1 == y1.1 && x0.1 != y0.1).then(|| Pinch {
        point: c.point,
        radius: [x0.0, x1.0, y0.0, y1.0]
            .into_iter()
            .fold(f64::INFINITY, f64::min),
    })
}

fn surface(body: &BRep, face: FaceHandle) -> Option<&SurfaceGeometry> {
    Some(&body.faces.get(face)?.surface.as_ref()?.geometry)
}

/// The farthest of `body`'s vertices from `p`.
fn size(body: &BRep, p: Point3) -> f64 {
    body.vertices
        .values()
        .map(|v| v.position.distance_to(&p))
        .fold(0.0, f64::max)
}

/// Whether `s` at the foot of `p` carries a face of `body`.
fn on_skin(body: &BRep, s: &SurfaceGeometry, p: &Point3) -> bool {
    let Some((u, v)) = s.closest_point(p) else {
        return false;
    };
    body.faces
        .keys()
        .filter(|&f| surface(body, f) == Some(s))
        .any(|f| {
            body.face_uv_trim_containment(f, s, u, v)
                .is_some_and(|c| c != FaceUvContainment::Outside)
        })
}

/// The pinches no contact of `contacts` stands at.
pub(crate) fn unmet(pinches: &[Pinch], contacts: &[NonManifoldContact]) -> Vec<NonManifoldContact> {
    pinches
        .iter()
        .filter(|p| {
            !contacts
                .iter()
                .any(|c| c.location.distance_to(&p.point) <= p.radius)
        })
        .map(|p| NonManifoldContact {
            location: p.point,
            kind: ContactKind::Vertex,
        })
        .collect()
}

#[cfg(test)]
#[path = "operation_tangent_pinch_tests.rs"]
mod tests;
