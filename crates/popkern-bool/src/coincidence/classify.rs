//! Orientation classification for coincident face pairs.
//!
//! Determines whether two coincident faces have the same or opposite
//! normal orientation. This is critical for correct boolean results:
//! the spec (SS3.3) prescribes different rules for each case.

use popkern_core::answer::{Answer, UndecidedReason};
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind, FaceHandle};

use crate::error::PointClassification;

use super::types::CoincidenceOrientation;

/// Points a boundary edge gives where the middles are not shared.
const ROUND: usize = 8;

/// Classify the orientation relationship between two coincident faces.
///
/// Reads each face's outward side (see [`outward_side`]) and compares
/// them: outward normals agreeing are `Same`-oriented, opposing
/// `Opposite`-oriented. The
/// outward direction is resolved by which side the operand's solid
/// material lies on, so it is correct regardless of how the cap plane's
/// normal and `orientation` flag were stored at construction.
///
/// The two are compared at ONE point ([`normals_agree`]): each face's
/// outward normal is known at its own middle, which on a curved surface
/// says nothing about the other's (two half balls of one sphere about
/// perpendicular axes have outward normals at their middles a right
/// angle apart, and read `Opposite`; PK-1147). A face's outward side is
/// one side of its surface throughout, so each outward side is kept as
/// a sign against its surface's normal and both surfaces' normals are
/// taken at the common point.
///
/// `None` when a face has no surface or no boundary; undecided when
/// nothing tells a face's material side.
pub(crate) fn classify_face_orientation(
    a: &BRep,
    face_a: FaceHandle,
    aabbs_a: &[(FaceHandle, Aabb)],
    b: &BRep,
    face_b: FaceHandle,
    aabbs_b: &[(FaceHandle, Aabb)],
    tolerance: &Tolerance,
) -> Option<Answer<CoincidenceOrientation>> {
    let (sa, sb) = (surface_of(a, face_a)?, surface_of(b, face_b)?);
    let (outward_a, outward_b) = (
        outward_side(a, face_a, aabbs_a, tolerance)?,
        outward_side(b, face_b, aabbs_b, tolerance)?,
    );
    let (side_a, side_b) = match (outward_a, outward_b) {
        (Answer::Known(a), Answer::Known(b)) => (a, b),
        (Answer::Undecided(r), _) | (_, Answer::Undecided(r)) => return Some(Answer::Undecided(r)),
    };
    let along = normals_agree(sa, sb, [side_a.at, side_b.at], tolerance, || {
        let mut round = a.face_outer_loop_sample_positions(face_a, ROUND);
        round.extend(b.face_outer_loop_sample_positions(face_b, ROUND));
        round
    })?;
    // Coincident surfaces' normals are parallel.
    if along.abs() < std::f64::consts::FRAC_1_SQRT_2 {
        return Some(Answer::Undecided(UndecidedReason::SidesAlike));
    }
    Some(Answer::Known(
        if (along > 0.0) == (side_a.along_normal == side_b.along_normal) {
            CoincidenceOrientation::Same
        } else {
            CoincidenceOrientation::Opposite
        },
    ))
}

/// The cosine between the two surfaces' normals at a point they both reach:
/// the first of `middles` within the resolution of both, else the one of
/// those and of `round` (points round both faces) nearest to both.
///
/// A spline surface ends, and past its end goes its own way: the normal at
/// the nearest point of it says nothing there of how the two lie.
fn normals_agree(
    sa: &SurfaceGeometry,
    sb: &SurfaceGeometry,
    middles: [Point3; 2],
    tolerance: &Tolerance,
    round: impl FnOnce() -> Vec<Point3>,
) -> Option<f64> {
    let read = |p: &Point3| {
        let (fa, fb) = (sa.closest_point(p)?, sb.closest_point(p)?);
        let off = |s: &SurfaceGeometry, (u, v): (f64, f64)| s.point_at(u, v).distance_to(p);
        let normal = |s: &SurfaceGeometry, (u, v): (f64, f64)| s.normal_at(u, v).normalized();
        Some((
            off(sa, fa).max(off(sb, fb)),
            normal(sa, fa)?.dot(&normal(sb, fb)?),
        ))
    };
    let mut best: Option<(f64, f64)> = None;
    for p in &middles {
        let Some(found) = read(p) else { continue };
        if tolerance.within_linear(found.0) {
            return Some(found.1);
        }
        best = best
            .into_iter()
            .chain([found])
            .min_by(|x, y| x.0.total_cmp(&y.0));
    }
    let round = round();
    best.into_iter()
        .chain(round.iter().filter_map(read))
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map(|(_, along)| along)
}

fn surface_of(brep: &BRep, face: FaceHandle) -> Option<&SurfaceGeometry> {
    brep.faces.get(face)?.surface.as_ref().map(|s| &s.geometry)
}

/// The side of a face's surface its body's material does not lie on.
#[derive(Debug, Clone, Copy)]
pub(super) struct Outward {
    /// Whether the surface's normal points out of the material.
    pub(super) along_normal: bool,
    /// The surface point it was read at.
    at: Point3,
}

/// The outward side of a face.
///
/// The stored surface normal and `SurfaceOnFace::orientation` flag do
/// not reliably encode the OUTWARD (away-from-solid) direction for
/// every face: a circle-extrude stores both of a cylinder's cap planes
/// with the same `+n` normal and `orientation = true`, so the bottom
/// cap — whose true outward normal is `-n` — would read `+n` (PK-435:
/// this flipped a bottom disc/rectangle coincident pair to `Opposite`
/// and dropped the kept union skin). It is read by MATERIAL SIDE: the
/// outward normal is the one under which a point just off the face lies
/// OUTSIDE the solid. Read at the middle of the face's boundary, and
/// where that tells nothing (a hole or a curved face's hollow there), at
/// a point inside the face. A sheet has no material: its flag names the
/// side it faces. Undecided when a solid's sides still read alike.
///
/// `None` when the face has no surface or no boundary.
pub(super) fn outward_side(
    brep: &BRep,
    face: FaceHandle,
    aabbs: &[(FaceHandle, Aabb)],
    tolerance: &Tolerance,
) -> Option<Answer<Outward>> {
    let sof = brep.faces.get(face)?.surface.as_ref()?;
    // Boundary positions sampled along edge CURVES, not just vertices:
    // a disc's rim carries exactly ONE vertex (the seam), so a
    // vertex-only "centroid" sits ON the rim — radially on the
    // adjacent wall surface — and both material probes below read
    // boundary noise (measured: the hub's bottom cap fell back to the
    // flag-adjusted normal and its coincident pair mis-typed
    // Opposite). Curve samples put the centroid at the true face middle.
    let positions = brep.face_outer_loop_sample_positions(face, 8);
    if positions.is_empty() {
        return None;
    }
    let ((u_min, u_max), (v_min, v_max)) =
        popkern_core::geometry::uv_projection::bounded_parameter_range(&positions, &sof.geometry);
    let (u, v) = ((u_min + u_max) * 0.5, (v_min + v_max) * 0.5);
    let n = positions.len() as f64;
    let sum = positions.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, p| {
        s + Vec3::new(p.x, p.y, p.z)
    });
    let middle = Point3::new(sum.x / n, sum.y / n, sum.z / n);

    let read = |probed: &Point3, (u, v): (f64, f64)| -> Answer<Outward> {
        let at = sof.geometry.point_at(u, v);
        let Some(axis) = sof.geometry.normal_at(u, v).normalized() else {
            return Answer::Undecided(UndecidedReason::SidesAlike);
        };
        material_side(brep, aabbs, probed, axis, tolerance)
            .map(|along_normal| Outward { along_normal, at })
    };
    let inside = || {
        let p = crate::operation::contact::face_interior_point(brep, face)?;
        Some((p, sof.geometry.closest_point(&p)?))
    };
    Some(read(&middle, (u, v)).or_ask(|alike| {
        let known = inside().map_or(Answer::Undecided(alike), |(p, uv)| read(&p, uv));
        if known.known().is_none() && brep.body_kind() == BodyKind::Sheet {
            return Answer::Known(Outward {
                along_normal: sof.orientation,
                at: sof.geometry.point_at(u, v),
            });
        }
        known
    }))
}

/// Whether the material by `p` lies on the `-axis` side (`axis` points
/// out of it), from a point just off `p` on either side.
fn material_side(
    brep: &BRep,
    aabbs: &[(FaceHandle, Aabb)],
    p: &Point3,
    axis: Vec3,
    tolerance: &Tolerance,
) -> Answer<bool> {
    let eps = (tolerance.linear() * 100.0).max(1.0e-5 * popkern_core::tuned_scale());
    let outside = |step: f64| {
        crate::classify::point_in_solid(&(*p + axis * step), brep, aabbs)
            .map(|c| c == PointClassification::Outside)
    };
    match (outside(eps), outside(-eps)) {
        (Answer::Known(plus), Answer::Known(minus)) if plus != minus => Answer::Known(plus),
        (Answer::Undecided(r), _) | (_, Answer::Undecided(r)) => Answer::Undecided(r),
        _ => Answer::Undecided(UndecidedReason::SidesAlike),
    }
}

#[cfg(test)]
#[path = "classify_tests.rs"]
mod tests;
