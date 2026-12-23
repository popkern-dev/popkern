//! The shared context of one cellular fragment classification, and the
//! point classification through its prepared operands (PK-814).

use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::answer::Answer;
use popkern_core::geometry::Point3;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::classify::{point_in_solid_final, point_in_solid_final_on};
use crate::error::PointClassification;
use crate::merge::graph::IntersectionGraph;

/// Shared context for one `classify_fragments_cellular` run: the
/// operands, their face AABBs, the coincident-overlap face sets, and
/// the calibrated probe offsets.
pub(in crate::cellular) struct ClassifyCtx<'a> {
    pub graph: &'a IntersectionGraph,
    pub brep_a: &'a BRep,
    pub brep_b: &'a BRep,
    pub aabbs_a: &'a [(FaceHandle, Aabb)],
    pub aabbs_b: &'a [(FaceHandle, Aabb)],
    pub overlap_a: &'a HashSet<FaceHandle>,
    pub overlap_b: &'a HashSet<FaceHandle>,
    pub probe_eps: f64,
    pub probe_eps_coarse: f64,
    pub tolerance: &'a Tolerance,
    /// Each operand prepared for ray classification (face windows kept
    /// across the classification, PK-814).
    pub rays_a: &'a crate::classify::RaySolid<'a>,
    pub rays_b: &'a crate::classify::RaySolid<'a>,
}

/// [`point_in_solid_final`] through `ctx`'s prepared operand when
/// `solid` and `aabbs` are one of the two (the uncached path otherwise),
/// read to a side of the boundary however near it
/// ([`crate::classify::disputed::side_read`]).
pub(super) fn classify_against(
    ctx: &ClassifyCtx<'_>,
    point: &Point3,
    solid: &BRep,
    aabbs: &[(FaceHandle, Aabb)],
    tolerance: &Tolerance,
) -> Answer<PointClassification> {
    let prepared = [ctx.rays_a, ctx.rays_b]
        .into_iter()
        .find(|r| std::ptr::eq(r.solid, solid) && std::ptr::eq(r.aabbs, aabbs));
    let class = match prepared {
        Some(rays) => point_in_solid_final_on(point, rays, tolerance),
        None => point_in_solid_final(point, solid, aabbs),
    };
    crate::classify::disputed::side_read(class, point, solid, aabbs)
}

/// Whether two verdicts are inside and outside, either way round.
pub(super) fn apart(a: Answer<PointClassification>, b: Answer<PointClassification>) -> bool {
    use PointClassification::{Inside, Outside};
    matches!(
        (a, b),
        (Answer::Known(Inside), Answer::Known(Outside))
            | (Answer::Known(Outside), Answer::Known(Inside))
    )
}

/// What a fragment's offset pair says of it: inside or outside the other
/// body where both sides read so, else on its boundary, with whether the
/// other body's outward normal agrees with the `+n` side (its material
/// behind the fragment's skin). A side nothing reads leaves the fragment
/// undecided: it is not "on the boundary".
pub(super) fn pair_class(
    plus: Answer<PointClassification>,
    minus: Answer<PointClassification>,
) -> (Answer<PointClassification>, Option<bool>) {
    use PointClassification::{Inside, OnBoundary, Outside};
    let (p, m) = match (plus, minus) {
        (Answer::Known(p), Answer::Known(m)) => (p, m),
        (undecided @ Answer::Undecided(_), _) | (_, undecided) => return (undecided, None),
    };
    match (p, m) {
        (Inside, Inside) | (Outside, Outside) => (plus, None),
        (Outside, Inside) => (Answer::Known(OnBoundary), Some(true)),
        (Inside, Outside) => (Answer::Known(OnBoundary), Some(false)),
        _ => (Answer::Known(OnBoundary), None),
    }
}

#[cfg(test)]
#[path = "fragment_classify_ctx_tests.rs"]
mod tests;
