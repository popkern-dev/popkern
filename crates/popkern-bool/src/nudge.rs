//! A boolean that declined between two faces, run again with one of them a
//! little way off: an explicit opt-in.
//!
//! Only the smaller of the two faces moves, a few resolutions along its own
//! normal, with the edges and corners on it; every other face, edge and
//! vertex of its body keeps its numbers. Its pieces in the result are brought
//! back onto the surface it came from, what hangs off them is worked out
//! again, and the result is measured: one that needs a wider tolerance to
//! close than it was given is not served.

use popkern_core::attempt::Climb;
use popkern_core::geometry::surface::SurfaceOnFace;
use popkern_core::precision::EntityHandle;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::entity_history::Origin;
use popkern_core::topology::{BRep, FaceHandle};

use crate::coincidence::fit::middle;
use crate::decision::BoolDecision;
use crate::error::{BoolError, BoolOperation, ResultFault};
use crate::face_boxes::body_face_aabbs;
use crate::merge::graph::Operand;

popkern_core::ladder! {
    /// Where the face the boolean declined at stands. `Nudged` is tried once
    /// per step.
    pub(crate) enum NudgeRung: "nudge" {
        /// Where it was given.
        AsGiven => "as given",
        /// A step along its normal, brought back after.
        Nudged => "one face nudged",
    }
}

/// How far the face goes, in resolutions along its normal: past where it can
/// be told from where it stood, and no farther than it takes.
const STEPS: [f64; 4] = [4.0, -4.0, 16.0, -16.0];

/// The face to move, and its surface as it was given.
struct Nudged {
    operand: Operand,
    face: FaceHandle,
    home: SurfaceOnFace,
}

/// A boolean, run again with one face nudged where it declines naming two.
///
/// The operands are not changed. The result lies on their own surfaces.
///
/// # Errors
///
/// The boolean's own error, where it names no two faces or no nudge serves.
pub fn boolean_with_nudge(op: BoolOperation, a: &BRep, b: &BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let given = || crate::operation::execute_boolean(op, a, b, &Tolerance::default());
        climb_from(given, op, [a, b])
    })
}

/// The climb, `given` the boolean with both faces where they were given.
fn climb_from(
    given: impl Fn() -> Result<BRep, BoolError>,
    op: BoolOperation,
    [a, b]: [&BRep; 2],
) -> Result<BRep, BoolError> {
    let tolerance = Tolerance::default();
    let mut order = vec![NudgeRung::AsGiven];
    order.resize(1 + STEPS.len(), NudgeRung::Nudged);
    let mut steps = STEPS.iter();
    let mut climb = Climb::of(order);
    let mut declined = None;
    while let Some(rung) = climb.next_rung() {
        match rung {
            NudgeRung::AsGiven => match given() {
                Err(e) if faces_named(&e).is_some() => {
                    climb.fell_back(BoolDecision::NudgeFallback {
                        operation: op,
                        declined: e.clone(),
                    });
                    declined = Some((smaller([a, b], &e), e));
                }
                settled => return climb.settle(settled),
            },
            NudgeRung::Nudged => {
                let (Some((Some(face), _)), Some(step)) = (&declined, steps.next()) else {
                    climb.skipped("no face to move");
                    continue;
                };
                match nudged(op, [a, b], face, step * tolerance.linear(), &tolerance) {
                    Ok(result) => {
                        climb.line(BoolDecision::NudgeServed {
                            operation: op,
                            operand: face.operand.index(),
                            face: face.face,
                            step: step * tolerance.linear(),
                        });
                        climb.served();
                        return Ok(result);
                    }
                    Err(BoolError::Cancelled) => {
                        return climb.settle(Err(BoolError::Cancelled));
                    }
                    Err(e) => climb.declined(e),
                }
            }
        }
    }
    Err(declined.map_or(BoolError::NoIntersection, |(_, e)| e))
}

/// The two faces `error` names, of the first body and of the second.
fn faces_named(error: &BoolError) -> Option<(FaceHandle, FaceHandle)> {
    match error {
        BoolError::CoincidentFaces { face_a, face_b }
        | BoolError::IntersectionFailed { face_a, face_b, .. } => Some((*face_a, *face_b)),
        BoolError::CurveNotCut { faces, .. }
        | BoolError::CurveGaveOut { faces, .. }
        | BoolError::UndecidedContact { faces, .. } => Some(*faces),
        _ => None,
    }
}

/// The smaller of the two faces `error` names, by its box.
fn smaller(bodies: [&BRep; 2], error: &BoolError) -> Option<Nudged> {
    let (f, g) = faces_named(error)?;
    let size = |body: &BRep, face| {
        let mut boxes = body_face_aabbs(body).into_iter();
        boxes.find(|b| b.0 == face).map(|(_, b)| b.diagonal())
    };
    let first = size(bodies[0], f)? <= size(bodies[1], g)?;
    let (operand, body, face) = if first {
        (Operand::A, bodies[0], f)
    } else {
        (Operand::B, bodies[1], g)
    };
    let home = body.faces.get(face)?.surface.clone()?;
    Some(Nudged {
        operand,
        face,
        home,
    })
}

/// The boolean with `face` moved `step` along its normal, its pieces brought
/// back in the result.
fn nudged(
    op: BoolOperation,
    [a, b]: [&BRep; 2],
    face: &Nudged,
    step: f64,
    tolerance: &Tolerance,
) -> Result<BRep, BoolError> {
    let body = if face.operand == Operand::A { a } else { b };
    let (_, normal) = middle(body, face.face).ok_or(BoolError::NudgeNotReturned { off: None })?;
    let away = body.face_surface_moved(face.face, normal * step);
    let away = away.ok_or(BoolError::NudgeNotReturned { off: None })?;
    let mut moved = body.clone();
    moved.bring_faces_onto(&[(face.face, away)])?;
    let bodies = if face.operand == Operand::A {
        [&moved, b]
    } else {
        [a, &moved]
    };
    let mut result = crate::operation::execute_boolean(op, bodies[0], bodies[1], tolerance)?;

    let source = moved.source(face.face);
    let is_piece = |f: &FaceHandle| match result.origin(EntityHandle::Face(*f)) {
        Origin::Piece(of) => of.contains(&source),
        Origin::From(_) | Origin::Between | Origin::New | Origin::Unstated => false,
    };
    let pieces: Vec<FaceHandle> = result.faces.keys().filter(is_piece).collect();
    // The surface moved and did not turn: a piece faces as it did.
    let home = |&f: &FaceHandle| {
        let own = result.faces.get(f)?.surface.as_ref()?;
        let geometry = face.home.geometry.clone();
        let orientation = own.orientation;
        Some((
            f,
            SurfaceOnFace {
                geometry,
                orientation,
            },
        ))
    };
    let back: Vec<_> = pieces.iter().filter_map(home).collect();
    let stamps = widest_stamp(&result);
    if !back.is_empty() {
        result.bring_faces_onto(&back)?;
    }
    // Where the step alone parted two faces, what stands between them now is
    // as thin as the move back left it.
    crate::slivers::cure_slivers(&mut result, tolerance);
    let off = widest_stamp(&result);
    if !tolerance.within_linear(off) && off > stamps {
        return Err(BoolError::NudgeNotReturned { off: Some(off) });
    }
    let valid = result.validate();
    valid.map_err(|e| BoolError::ValidationFailed(ResultFault::Invalid(Box::new(e))))?;
    Ok(result)
}

/// The loosest an edge or vertex of `body` says it is.
fn widest_stamp(body: &BRep) -> f64 {
    let edges = body.edges.values().filter_map(|e| e.tolerance);
    let vertices = body.vertices.values().filter_map(|v| v.tolerance);
    edges.chain(vertices).fold(0.0, f64::max)
}

#[cfg(test)]
#[path = "nudge_tests.rs"]
mod tests;
