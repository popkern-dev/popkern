//! Undecided contacts decline (tangency design §4.2, §6.1, I4; audit G1).
//!
//! Where two operand faces come within the linear reach of each other at
//! a critical point of their gap and the contact classifier cannot tell
//! a touch from a crossing (its readings on two rings disagree), the
//! boolean has no decision to build on: a touch needs a vertex there, a
//! crossing needs the faces' records through it. A record of the same
//! face pair passing within the reach carries the point (the crossing's
//! curves are there, and the vertex table decides the point on them);
//! with none, serving would guess, so the intersection stage declines
//! `BoolError::UndecidedContact` with the classifier's reason, and an
//! `UndecidedContact` shadow line records it.

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::tolerance::Tolerance;

use crate::error::{BoolDiagnostics, BoolError, EntityRef, Stage};
use crate::intersect::IntersectionRecord;
use crate::parallel::ff_parallel::ff_parallel_contacts::FaceContact;

/// The first undecided contact no record of its face pair carries, as
/// the intersection stage's decline; `None` when every one is carried.
pub(crate) fn decline_uncarried(
    undecided: &[(
        FaceContact,
        popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason,
    )],
    records: &[IntersectionRecord],
    tolerance: &Tolerance,
) -> Option<BoolDiagnostics> {
    let reach = tolerance.linear_reach();
    let carried = |c: &FaceContact| {
        records
            .iter()
            .filter(|r| r.face_a == c.face_a && r.face_b == c.face_b)
            .any(|r| {
                let curve = &r.curve.curve_3d;
                crate::curve_projection::project_onto_curve_dense(curve, &c.point)
                    .is_some_and(|t| curve.point_at(t).distance_to(&c.point) <= reach)
            })
    };
    let (c, reason) = undecided.iter().find(|(c, _)| !carried(c))?;
    popkern_core::decision::emit(crate::decision::BoolDecision::UndecidedContact {
        contact: c.clone(),
        reason: *reason,
    });
    let error = BoolError::UndecidedContact {
        location: c.point,
        faces: (c.face_a, c.face_b),
        reason: Box::new(*reason),
    };
    let mut diagnostics = BoolDiagnostics {
        failed_stage: Some(Stage::Intersection),
        intersection_curves: records.iter().map(|r| r.curve.clone()).collect(),
        ..BoolDiagnostics::default()
    };
    diagnostics.add(crate::error::DiagnosticEntry {
        severity: crate::error::Severity::Error,
        phase: Stage::Intersection,
        message: error.to_string(),
        entities: vec![EntityRef::FacePair(c.face_a, c.face_b)],
        location: Some(c.point),
        measured_value: Some(c.gap),
        remediation: Some(error.remediation_hint()),
    });
    diagnostics.error = Some(error);
    Some(diagnostics)
}

#[cfg(test)]
#[path = "contact_undecided_tests.rs"]
mod tests;
