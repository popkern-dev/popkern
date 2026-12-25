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
//! an inside: somewhere between its two branches the surfaces come a
//! linear tolerance apart, with the signs of a crossing, while both
//! operands' skins are still the two surfaces (an edge between two faces of
//! one surface, a seam, does not end a skin). The bisector alone does not
//! say: an edge crossing a wedge aslant ends it there while it runs on
//! beside a branch (PT-V 10111191, a box's edge 6 um from the touch). A
//! wedge an edge cuts off sooner is thinner than the tolerance wherever it lies (PK-1131):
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

/// The directions a wedge is read along, as shares of the way from one of
/// its branches to the other: the bisector first, which opens soonest.
const ACROSS: [f64; 9] = [0.5, 0.4, 0.6, 0.3, 0.7, 0.2, 0.8, 0.1, 0.9];

/// Halvings of the step that left a skin, to read the gap at its edge.
const TO_THE_EDGE: usize = 12;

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
    // The gap toward `d` at `r`, while both skins reach there.
    let read = |d: Vec3, r: f64| -> Option<f64> {
        let at = c.point + d * r;
        let carried = on_skin(a, sa, &at) && on_skin(b, sb, &at);
        carried.then(|| gap(&at)).flatten()
    };
    // Where the surfaces open toward `d`, and which is above.
    let opens = |d: Vec3| -> Option<(f64, bool)> {
        let open = |r: f64, g: f64| (g.abs() > reach).then_some((r, g > 0.0));
        let mut last = 0.0;
        let mut r = reach;
        while r <= largest {
            let Some(g) = read(d, r) else {
                let (mut on, mut off) = (last, r);
                for _ in 0..TO_THE_EDGE {
                    let middle = 0.5 * (on + off);
                    match read(d, middle) {
                        Some(_) => on = middle,
                        None => off = middle,
                    }
                }
                return open(on, read(d, on)?);
            };
            if let Some(found) = open(r, g) {
                return Some(found);
            }
            last = r;
            r *= STEP;
        }
        None
    };
    // Where the wedge between two branches opens.
    let wedge = |from: Vec3, to: Vec3| {
        ACROSS
            .iter()
            .filter_map(|&k| (from * (1.0 - k) + to * k).normalized())
            .find_map(opens)
    };
    let [p, q] = c.branches;
    let [x0, x1, y0, y1] = [wedge(p, q)?, wedge(-p, -q)?, wedge(p, -q)?, wedge(-p, q)?];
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
