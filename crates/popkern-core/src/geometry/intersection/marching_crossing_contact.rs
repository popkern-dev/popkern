//! The contact a march stands beside: a crossing with its zone and
//! branches, or a touch with its zone.

use super::MarchSample;
use super::marching_crossing::Window;
use crate::geometry::Vec3;
use crate::geometry::intersection::contact_classify::{
    ContactScale, SurfaceContactKind, relative_bending,
};
use crate::geometry::intersection::contact_discovery::{SurfaceContact, contact_from};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// The normals' sine below which the march looks for a crossing ahead.
pub(super) const NEAR_TANGENT: f64 = 0.05;

/// The sine between the surfaces' normals at `sample`.
pub(super) fn normals_sine(
    s1: &SurfaceGeometry,
    s2: &SurfaceGeometry,
    sample: &MarchSample,
) -> Option<f64> {
    let n1 = s1.normal_at(sample.u1, sample.v1).normalized()?;
    let n2 = s2.normal_at(sample.u2, sample.v2).normalized()?;
    Some(n1.cross(&n2).length())
}

/// The crossing at or near `sample` (`h` the difference step): the
/// contact, its zone (where the surfaces lie within the tolerance) and
/// the branch directions. `None` where the surfaces are not near tangent
/// or meet in no crossing there.
pub(super) fn crossing_near(
    (s1, w1): (&SurfaceGeometry, Window),
    (s2, w2): (&SurfaceGeometry, Window),
    sample: &MarchSample,
    (extent, near_tangent): (f64, f64),
    tolerance: &Tolerance,
) -> Option<(SurfaceContact, f64, Vec<Vec3>)> {
    let contact = contact_near(
        (s1, w1),
        (s2, w2),
        sample,
        (extent, near_tangent),
        tolerance,
    )?;
    let (zone, branches) = crossing_of(&contact, tolerance)?;
    Some((contact, zone, branches))
}

/// The contact at or near `sample`, of any kind.
pub(super) fn contact_near(
    (s1, w1): (&SurfaceGeometry, Window),
    (s2, w2): (&SurfaceGeometry, Window),
    sample: &MarchSample,
    (extent, near_tangent): (f64, f64),
    tolerance: &Tolerance,
) -> Option<SurfaceContact> {
    if normals_sine(s1, s2, sample)? >= near_tangent {
        return None;
    }
    let width = |w: Window| (w.0.1 - w.0.0).abs().max((w.1.1 - w.1.0).abs());
    let scale = ContactScale {
        linear: tolerance.linear(),
        extent: extent.max(tolerance.linear()),
    };
    let h = 1e-6 * width(w1).max(1e-9);
    contact_from((s1, w1), (s2, w2), (sample.u1, sample.v1), h, scale)
}

/// The zone and branch directions of `contact` where it is a crossing.
pub(super) fn crossing_of(
    contact: &SurfaceContact,
    tolerance: &Tolerance,
) -> Option<(f64, Vec<Vec3>)> {
    let SurfaceContactKind::CrossingPoint { branches } = &contact.classification.kind else {
        return None;
    };
    let branches: Vec<Vec3> = branches.iter().filter_map(|b| b.normalized()).collect();
    let lambda = contact
        .classification
        .eigenvalues
        .map(|[l0, l1]| l0.abs().min(l1.abs()))
        .filter(|l| *l > 0.0)?;
    let zone = (2.0 * tolerance.linear() / lambda).sqrt();
    Some((zone, branches))
}

/// How far out from the touch `contact` the surfaces may still lie within
/// the tolerance of each other, along its flattest way: a loop they meet
/// in no deeper than the tolerance lies all inside it, and is the touch. A
/// march that never leaves it has found a point, however long it goes
/// round (a domed block in a ring torus: 225,000 steps of 1e-5 round one
/// touch, WT-I 1808).
pub(super) fn touch_zone(contact: &SurfaceContact, tolerance: &Tolerance) -> Option<f64> {
    let [l0, l1] = contact.classification.eigenvalues?;
    let flattest = l0.abs().min(l1.abs());
    (flattest > 0.0).then(|| (2.0 * tolerance.linear() / flattest).sqrt())
}

/// Whether the surfaces cross too steeply at `sample` for it to lie in the
/// zone of a touch. Beside a touch, where the gap between them is
/// `½ xᵀDx` less what it is at the touch, their normals part by `|Dx|`, and
/// `|Dx|² ≤ λ · xᵀDx` for the sharper bending `λ`: with the gap within the
/// tolerance at both, by no more than `√(2λ(ε + gap))`. The bending is read at
/// `sample`, never flatter than faces `extent` across bend, with room for it
/// to be [`SHARPER`] times that at the touch. `false`, claiming nothing, where
/// it can't be read. (Looking for the contact beside every seed of a face in
/// marches was a third of a body's validation, RG-V 12305.)
pub(super) fn clear_of_touches(
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    sample: &MarchSample,
    extent: f64,
    tolerance: &Tolerance,
) -> bool {
    let (uv1, uv2) = ((sample.u1, sample.v1), (sample.u2, sample.v2));
    let Some(sine) = normals_sine(s1, s2, sample) else {
        return false;
    };
    let Some([low, high]) = relative_bending((s1, uv1), (s2, uv2)) else {
        return false;
    };
    let gap = s1
        .point_at(uv1.0, uv1.1)
        .distance_to(&s2.point_at(uv2.0, uv2.1));
    let sharpest = SHARPER * low.abs().max(high.abs()).max(1.0 / extent);
    sine * sine > 2.0 * sharpest * (tolerance.linear() + gap)
}

/// How many times sharper than beside it two surfaces may bend apart at a
/// touch.
const SHARPER: f64 = 16.0;

/// The march sample at a contact.
pub(super) fn sample_at(contact: &SurfaceContact) -> MarchSample {
    MarchSample {
        u1: contact.uv1.0,
        v1: contact.uv1.1,
        u2: contact.uv2.0,
        v2: contact.uv2.1,
        point: contact.point,
    }
}
