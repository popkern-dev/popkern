//! What a nudge moves, what it leaves, and when it does not serve.

use popkern_core::decision::record;
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::{Point3, Transform3, Vec3};

use super::*;

const SIZE: f64 = 0.01;

/// A block `side` across standing at `at`.
fn block(at: [f64; 3], side: f64) -> BRep {
    let profile = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)];
    let profile = profile.map(|(x, y)| Point3::new(at[0] + x, at[1] + y, at[2]));
    BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), side).unwrap()
}

/// A rod along z out of the block's top.
fn rod() -> BRep {
    let rod = BRep::cylinder(0.2 * SIZE, 2.0 * SIZE).unwrap();
    let to = Transform3::translation(0.4 * SIZE, 0.45 * SIZE, 0.5 * SIZE);
    rod.transform(&to).unwrap()
}

/// The face of `body` whose surface holds `p` and faces along `n`.
fn face_at(body: &BRep, p: [f64; 3], n: [f64; 3]) -> FaceHandle {
    let (p, n) = (Point3::new(p[0], p[1], p[2]), Vec3::new(n[0], n[1], n[2]));
    let holds = |f: &FaceHandle| {
        let s = &body.faces[*f].surface.as_ref().unwrap().geometry;
        let (u, v) = s.closest_point(&p).unwrap();
        s.point_at(u, v).distance_to(&p) < 1e-9 && s.normal_at(u, v).dot(&n).abs() > 0.99
    };
    body.faces.keys().find(holds).unwrap()
}

/// The boolean served by a nudge, its first try declining at `faces`.
fn after(
    op: BoolOperation,
    [a, b]: [&BRep; 2],
    faces: (FaceHandle, FaceHandle),
) -> (Result<BRep, BoolError>, Vec<BoolDecision>) {
    let declined = BoolError::CoincidentFaces {
        face_a: faces.0,
        face_b: faces.1,
    };
    let given = || Err(declined.clone());
    let (result, log) = record(|| climb_from(given, op, [a, b]));
    let climb = log.climbs_of("nudge").next().expect("a climb");
    assert_eq!(climb.attempts[0].rung, "as given");
    assert_eq!(climb.served(), Some("one face nudged"));
    let said = log.details::<BoolDecision>().cloned().collect();
    (result, said)
}

fn numbers(body: &BRep) -> (Vec<String>, Vec<String>, Vec<String>) {
    let sorted = |mut v: Vec<String>| {
        v.sort();
        v
    };
    (
        sorted(
            body.faces
                .values()
                .map(|f| format!("{:?}", f.surface))
                .collect(),
        ),
        sorted(
            body.edges
                .values()
                .map(|e| format!("{:?}", e.curve))
                .collect(),
        ),
        sorted(
            body.vertices
                .values()
                .map(|v| format!("{:?}", v.position))
                .collect(),
        ),
    )
}

/// The rod's end nudged: everything the end does not touch has the numbers
/// the plain boolean gives, bit for bit, and the end is back on its plane.
#[test]
fn a_nudge_moves_one_face_and_leaves_the_rest_bit_for_bit() {
    let (a, b) = (block([0.0; 3], SIZE), rod());
    let top = face_at(&a, [0.5 * SIZE, 0.5 * SIZE, SIZE], [0.0, 0.0, 1.0]);
    let end = face_at(&b, [0.4 * SIZE, 0.45 * SIZE, 0.5 * SIZE], [0.0, 0.0, 1.0]);
    for op in [BoolOperation::Subtraction, BoolOperation::Union] {
        let plain = crate::operation::execute_boolean(op, &a, &b, &Tolerance::default()).unwrap();
        let (result, said) = after(op, [&a, &b], (top, end));
        let result = result.unwrap();
        assert!(said.iter().any(|d| matches!(
            d,
            BoolDecision::NudgeServed { operand: 1, face, .. } if *face == end
        )));
        assert!(result.validate_all().is_empty());
        assert_eq!(widest_stamp(&result), widest_stamp(&plain));
        let ((f0, e0, v0), (f1, e1, v1)) = (numbers(&plain), numbers(&result));
        assert_eq!(f0, f1, "every surface is an operand's own");
        // The rod's end, its rim and its seam up to it: nothing else.
        let new = |old: &[String], new: &[String]| new.iter().filter(|n| !old.contains(n)).count();
        assert!(new(&e0, &e1) <= 2, "{} edges", new(&e0, &e1));
        assert!(new(&v0, &v1) <= 1);
    }
}

/// Two blocks with their tops flush: the step the nudge opens between
/// them is gone once the face is back.
#[test]
fn flush_faces_parted_by_the_step_are_flush_again() {
    let (a, b) = (
        block([0.0; 3], SIZE),
        block([0.5 * SIZE, 0.25 * SIZE, 0.5 * SIZE], 0.5 * SIZE),
    );
    let top = [0.75 * SIZE, 0.5 * SIZE, SIZE];
    let faces = (
        face_at(&a, top, [0.0, 0.0, 1.0]),
        face_at(&b, top, [0.0, 0.0, 1.0]),
    );
    let (result, _) = after(BoolOperation::Union, [&a, &b], faces);
    let result = result.unwrap();
    assert!(result.validate_all().is_empty());
    assert!(crate::slivers::find_slivers(&result, &Tolerance::default()).is_empty());
}

#[test]
fn a_decline_that_names_no_two_faces_is_the_answer() {
    let (a, b) = (block([0.0; 3], SIZE), rod());
    let given = || Err(BoolError::NoIntersection);
    let (result, log) = record(|| climb_from(given, BoolOperation::Union, [&a, &b]));
    assert!(matches!(result, Err(BoolError::NoIntersection)));
    assert!(log.climbs_of("nudge").next().is_none(), "nothing was moved");
    let served = boolean_with_nudge(BoolOperation::Union, &a, &b);
    assert_eq!(served.unwrap().faces.len(), 8);
}
