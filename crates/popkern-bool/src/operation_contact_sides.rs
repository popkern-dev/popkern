//! How two bodies meeting in no curve lie, read from where they touch
//! (W3d, tangency design §4.6 and §4.8).
//!
//! At an isolated touch the contact classifier says on which side of
//! A's surface B's surface lies (`ContactSide`, from the relative
//! curvature `D = II_A − II_B` or the gap on a ring). With each face's
//! material side that is the local relation of the bodies:
//!
//! - outward normals opposed, B's surface outside A: the bodies lie on
//!   either side of the touch, apart (an external touch);
//! - outward normals agreeing, B's surface outside A: B's material
//!   reaches round A's surface there, A in B (an internal touch);
//! - outward normals agreeing, B's surface inside A: B in A;
//! - outward normals opposed, B's surface inside A: the materials
//!   overlap past the touch, which a touch cannot do; no reading.
//!
//! The boundaries cross nowhere, so the relation at one touch is the
//! bodies' relation. It is a stronger reading than a probe's ray
//! parity, which a box or a seam can mislead: the no-intersection route
//! classifies by the touches and the probes confirm (they decide alone
//! only where there is no touch).

use popkern_core::geometry::intersection::contact_classify::ContactSide;
use popkern_core::topology::{BRep, FaceHandle};

use crate::parallel::ff_parallel::ff_parallel_contacts::FaceContact;

/// How the bodies lie.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Relation {
    /// Their interiors are disjoint.
    Apart,
    /// A lies in B.
    AInB,
    /// B lies in A.
    BInA,
}

/// What the touches say.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sides {
    /// No touch is read (none, or none with a reading).
    Silent,
    /// Every touch read says this.
    Say(Relation),
    /// Touches read differently: a reading is wrong somewhere.
    Disagree,
}

/// The relation every touch of `contacts` with a reading says.
pub(crate) fn contact_sides(a: &BRep, b: &BRep, contacts: &[FaceContact]) -> Sides {
    let mut said = None;
    for c in contacts {
        let Some(r) = touch_relation(a, b, c) else {
            continue;
        };
        match said {
            None => said = Some(r),
            Some(s) if s != r => return Sides::Disagree,
            Some(_) => {}
        }
    }
    said.map_or(Sides::Silent, Sides::Say)
}

/// The local relation at one touch (module docs); `None` without a
/// side, a normal, or a consistent reading.
fn touch_relation(a: &BRep, b: &BRep, c: &FaceContact) -> Option<Relation> {
    let side = c.side?;
    let (na, along_a) = outward(a, c.face_a, c.uv_a)?;
    let (nb, _) = outward(b, c.face_b, c.uv_b)?;
    // B's surface on A's outward side: the side the evaluated normal
    // names, turned by A's face sense.
    let b_outside_a = (side == ContactSide::AlongNormal) == along_a;
    let agree = na.dot(&nb) > 0.0;
    match (agree, b_outside_a) {
        (false, true) => Some(Relation::Apart),
        (true, true) => Some(Relation::AInB),
        (true, false) => Some(Relation::BInA),
        (false, false) => None,
    }
}

/// `face`'s outward unit normal at `uv`, and whether its surface's
/// evaluated normal points out.
pub(super) fn outward(
    body: &BRep,
    face: FaceHandle,
    uv: (f64, f64),
) -> Option<(popkern_core::geometry::Vec3, bool)> {
    let s = body.faces.get(face)?.surface.as_ref()?;
    // At a chart's pole the partials alone give no normal.
    let n = popkern_core::geometry::chart::unit_normal(&s.geometry, uv)?;
    Some(if s.orientation {
        (n, true)
    } else {
        (-n, false)
    })
}

/// The relation the probes decided: A's probes inside B, or outside
/// it and B's inside A or outside it; `None` where they did not agree
/// or found only the boundary.
pub(crate) fn probed(
    forward: &super::relation_probes::ProbeTally,
    reverse: Option<&super::relation_probes::ProbeTally>,
) -> Option<Relation> {
    use crate::error::PointClassification::{Inside, Outside};
    match (forward.verdict()?, reverse.and_then(|r| r.verdict())) {
        (Inside, _) => Some(Relation::AInB),
        (Outside, Some(Inside)) => Some(Relation::BInA),
        (Outside, Some(Outside)) => Some(Relation::Apart),
        _ => None,
    }
}

/// Record touches that contradict each other (a reading is wrong
/// somewhere), with what the probes, now deciding alone, say.
pub(crate) fn record_disagreement(sides: Sides, probed: Option<Relation>) {
    if sides == Sides::Disagree {
        popkern_core::decision::emit(crate::decision::BoolDecision::TouchesDisagree { probed });
    }
}

/// What the route does with the touches' and the probes' readings.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Decision {
    /// Serve as the bodies lie so.
    Serve(Relation),
    /// The probes alone decide, as without touches.
    Probes,
    /// The touches and the probes contradict each other: decline.
    Contradicted,
}

/// The touches decide and the probes confirm: a probe verdict agreeing
/// serves it, one contradicting it declines, and probes that disagree
/// among themselves or found only the boundary leave the touches'
/// reading to stand. Without a reading (or with touches disagreeing)
/// the probes decide alone.
pub(crate) fn decide(sides: Sides, probes: Option<Relation>) -> Decision {
    use popkern_core::mechanism::{Mechanism, enabled};
    if !enabled(Mechanism::ContactSides) {
        return Decision::Probes;
    }
    match (sides, probes) {
        (Sides::Say(r), Some(p)) if p == r => Decision::Serve(r),
        (Sides::Say(_), Some(_)) => Decision::Contradicted,
        (Sides::Say(r), None) => Decision::Serve(r),
        (Sides::Silent | Sides::Disagree, _) => Decision::Probes,
    }
}

#[cfg(test)]
#[path = "operation_contact_sides_tests.rs"]
mod tests;
