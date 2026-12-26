//! Whether every face bears out how two bodies were read to lie, where
//! some of their faces coincide and no intersection curve was found
//! (PK-1466).
//!
//! A few probes that agree settle the relation of two bodies whose
//! boundaries never cross: each boundary is then on one side of the
//! other throughout. Coincident faces take that away. One boundary may
//! leave the other along the edge of a shared area, tangent to it, with
//! no crossing curve anywhere: a box with every edge rounded and its
//! copy slid along share four sides and four rounds, and the copy's end
//! curls away from the shared sides tangentially. Three probes of the
//! part inside agreed, and the cut was served empty.
//!
//! A face still lies on one side of the other body, or on it, wherever
//! no curve crosses it. So every face of both bodies is asked, and one
//! that contradicts the relation declines it: material is never lost on
//! the word of the faces that happened to be asked first.

use popkern_core::answer::Answer;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::contact_sides::Relation;
use super::relation_probes::{ProbeTally, face_interior_points};
use crate::classify::point_in_solid_final;
use crate::error::{BoolError, PointClassification};
use crate::postprocess::zero_thickness::on_body_boundary;

/// Points asked of a face: a coincident face may lie partly off the
/// other body, so one point cannot speak for all of it.
const POINTS_PER_FACE: usize = 9;

/// A body with its face boxes.
type Boxed<'a> = (&'a BRep, &'a [(FaceHandle, Aabb)]);

/// `relation` borne out by every face of both bodies, or the decline
/// naming the operand whose faces contradict it.
pub(super) fn confirm(
    relation: Relation,
    a: Boxed<'_>,
    b: Boxed<'_>,
    tolerance: &Tolerance,
) -> Result<(), BoolError> {
    use PointClassification::{Inside, Outside};
    // The side each body's faces must never be found on.
    let (never_a, never_b) = match relation {
        Relation::AInB => (Outside, Inside),
        Relation::BInA => (Inside, Outside),
        Relation::Apart => (Inside, Inside),
    };
    for (operand, body, other, never) in [(0, a, b, never_a), (1, b, a, never_b)] {
        let tally = every_face(body.0, other, tolerance);
        let found = match never {
            Inside => tally.inside,
            _ => tally.outside,
        };
        if found > 0 {
            return Err(tally.undecided(operand));
        }
    }
    Ok(())
}

/// How points of every face of `body` lie against `other`.
fn every_face(body: &BRep, other: Boxed<'_>, tolerance: &Tolerance) -> ProbeTally {
    let mut tally = ProbeTally::default();
    let mut faces: Vec<FaceHandle> = body.faces.keys().collect();
    faces.sort();
    for p in faces
        .into_iter()
        .flat_map(|f| face_interior_points(body, f, POINTS_PER_FACE))
    {
        tally.probes += 1;
        if on_body_boundary(&p, other.0, other.1, tolerance) {
            tally.on_boundary += 1;
            continue;
        }
        match point_in_solid_final(&p, other.0, other.1) {
            Answer::Known(PointClassification::Inside) => tally.inside += 1,
            Answer::Known(PointClassification::Outside) => tally.outside += 1,
            Answer::Known(PointClassification::OnBoundary) => tally.on_boundary += 1,
            // Says nothing for or against: its face's other points do.
            Answer::Undecided(_) => {}
        }
    }
    tally
}
