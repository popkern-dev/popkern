//! Where rays do not decide whether a solid holds a point (PK-1424).
//!
//! Rays from a point on a face vote either way, and rays that graze or
//! lose a root vote wrong, so a tie says nothing about where the point
//! lies: it used to be reported as "on the boundary". The geometry is
//! asked instead. A point within the tolerance of a face is on the
//! boundary; any other point's winding number about the faces says
//! whether they hold it. Both are measurements, dearer than a ray, and
//! run only for a point the rays dispute.

use popkern_core::answer::{Answer, UndecidedReason};
use popkern_core::geometry::Point3;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};
use popkern_math::hash::FastHashSet;

use crate::decision::BoolDecision;
use crate::error::PointClassification;

/// How the rays cast from a point voted; an inconclusive ray is no vote.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RayVotes {
    /// Rays crossing the boundary an odd number of times.
    pub inside: u32,
    /// Rays crossing it an even number of times.
    pub outside: u32,
}

/// Where `point` lies to the faces of `face_aabbs`, the `votes` of its
/// rays not deciding. Recorded
/// ([`BoolDecision::RaysDisputed`], [`BoolDecision::RaysUndecided`]).
pub(super) fn settle(
    point: &Point3,
    solid: &BRep,
    face_aabbs: &[(FaceHandle, Aabb)],
    tolerance: &Tolerance,
    votes: RayVotes,
) -> Answer<PointClassification> {
    let answer = if crate::postprocess::zero_thickness::on_body_boundary(
        point, solid, face_aabbs, tolerance,
    ) {
        Answer::Known(PointClassification::OnBoundary)
    } else {
        wound(point, solid, face_aabbs).or_ask(|_| {
            Answer::Undecided(UndecidedReason::RaysUndecided {
                inside: votes.inside,
                outside: votes.outside,
            })
        })
    };
    popkern_core::decision::emit(match answer {
        Answer::Known(settled) => BoolDecision::RaysDisputed { votes, settled },
        Answer::Undecided(_) => BoolDecision::RaysUndecided { votes },
    });
    answer
}

/// `class` of a point put beside a face to read that side of it: one
/// within the tolerance of a face is still on one side of it, and its
/// winding number says which. On the boundary only where that does not
/// settle. Taken as on the boundary, a sliver beside a contact read
/// neither in nor out and a difference lost it (corpus YW-V 12108).
pub(crate) fn side_read(
    class: Answer<PointClassification>,
    point: &Point3,
    solid: &BRep,
    face_aabbs: &[(FaceHandle, Aabb)],
) -> Answer<PointClassification> {
    match class {
        Answer::Known(PointClassification::OnBoundary) => {
            wound(point, solid, face_aabbs).or_ask(|_| class)
        }
        told => told,
    }
}

/// Whether the faces of `face_aabbs` (which may be one shell of several)
/// wind round `point`.
fn wound(
    point: &Point3,
    solid: &BRep,
    face_aabbs: &[(FaceHandle, Aabb)],
) -> Answer<PointClassification> {
    let asked: FastHashSet<FaceHandle> = face_aabbs.iter().map(|(f, _)| *f).collect();
    solid
        .material_holds_among(*point, &|f| asked.contains(&f))
        .map(|held| {
            if held {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            }
        })
}

#[cfg(test)]
#[path = "classify_disputed_tests.rs"]
pub(crate) mod tests;
