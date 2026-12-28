//! Tests for BoolError variant coverage and boolean_ref / naming paths.
//!
//! Covers Gap 1 (error path coverage) and Gap 4 (boolean_ref / naming).

#[cfg(test)]
use popkern_core::{
    geometry::Vec3,
    naming::{Minting, OperationId},
    topology::{BRep, FaceHandle},
};

use crate::error::{BoolError, BoolOperation, Classification, PointClassification, Stage};

/// Translate all vertices and geometry of a BRep by a vector offset.
fn translate(mut brep: BRep, offset: Vec3) -> BRep {
    use popkern_core::geometry::{curve::CurveGeometry, surface::SurfaceGeometry};
    for (_, vertex) in &mut brep.vertices {
        vertex.position = vertex.position + offset;
    }
    for (_, face) in &mut brep.faces {
        if let Some(ref mut sof) = face.surface
            && let SurfaceGeometry::Plane { ref mut origin, .. } = sof.geometry
        {
            *origin = *origin + offset;
        }
    }
    for (_, edge) in &mut brep.edges {
        if let Some(ref mut coe) = edge.curve
            && let CurveGeometry::Line { ref mut origin, .. } = coe.geometry
        {
            *origin = *origin + offset;
        }
    }
    brep
}

// ── Gap 1: BoolError variant construction and matching ─────────────────

/// A pair of faces the solver gave up on.
fn pair_failed() -> BoolError {
    BoolError::IntersectionFailed {
        face_a: FaceHandle::default(),
        face_b: FaceHandle::default(),
        reason: Box::new(popkern_core::error::CoreError::TooManyIntersectionCurves { limit: 7 }),
    }
}

#[test]
fn a_failed_pair_names_its_faces_and_why() {
    let msg = pair_failed().to_string();
    assert!(msg.contains("face_a=") && msg.contains("face_b="), "{msg}");
    assert!(msg.contains("more than 7 curves"), "{msg}");
}

#[test]
fn classification_failed_error_formats_correctly() {
    let err = BoolError::ClassificationFailed {
        face: FaceHandle::default(),
        reason: "all rays inconclusive".to_string(),
    };
    let msg = format!("{err}");
    assert!(
        msg.contains("classification failed"),
        "unexpected message: {msg}"
    );
    assert!(msg.contains("all rays inconclusive"));
}

#[test]
fn classification_failed_matches_pattern() {
    let fh = FaceHandle::default();
    let err = BoolError::ClassificationFailed {
        face: fh,
        reason: "no rays".to_string(),
    };
    assert!(matches!(err, BoolError::ClassificationFailed { face, .. } if face == fh));
}

#[test]
fn split_failed_error_formats_correctly() {
    let err = BoolError::SplitFailed {
        face: FaceHandle::default(),
        why: Box::new(popkern_core::euler::EulerError::UnknownEdge(
            Default::default(),
        )),
    };
    let msg = format!("{err}");
    assert!(msg.contains("face split failed"), "unexpected: {msg}");
    assert!(msg.contains("is not in the body"));
}

#[test]
fn merge_failed_error_formats_correctly() {
    let err = BoolError::MergeFailed {
        stage: "loop_walk".to_string(),
        reason: "non-manifold edge".to_string(),
    };
    let msg = format!("{err}");
    assert!(msg.contains("merge failed"), "unexpected: {msg}");
    assert!(msg.contains("non-manifold edge"));
}

#[test]
fn validation_failed_error_formats_correctly() {
    let err = BoolError::ValidationFailed("open shell".to_string());
    let msg = format!("{err}");
    assert!(
        msg.contains("result validation failed"),
        "unexpected: {msg}"
    );
    assert!(msg.contains("open shell"));
}

#[test]
fn degenerate_input_error_formats_correctly() {
    let err = BoolError::DegenerateInput("zero-volume solid".to_string());
    let msg = format!("{err}");
    assert!(msg.contains("degenerate input"), "unexpected: {msg}");
    assert!(msg.contains("zero-volume solid"));
}

#[test]
fn coincident_faces_error_formats_correctly() {
    let err = BoolError::CoincidentFaces {
        face_a: FaceHandle::default(),
        face_b: FaceHandle::default(),
    };
    let msg = format!("{err}");
    assert!(msg.contains("coincident faces"), "unexpected: {msg}");
}

#[test]
fn no_intersection_error_formats_correctly() {
    let err = BoolError::NoIntersection;
    let msg = format!("{err}");
    assert!(msg.contains("solids do not intersect"), "unexpected: {msg}");
}

#[test]
fn bool_error_is_send_sync() {
    // Verify BoolError can be sent across threads (important for async callers).
    fn assert_send<T: Send>() {}
    fn assert_sync<T: Sync>() {}
    assert_send::<BoolError>();
    assert_sync::<BoolError>();
}

// ── Auxiliary enum coverage ────────────────────────────────────────────

#[test]
fn stage_variants_debug_format() {
    // Verify all Stage variants are representable and debuggable.
    let stages = [
        Stage::Intersection,
        Stage::Split,
        Stage::Classification,
        Stage::Selection,
        Stage::Merge,
        Stage::Validation,
    ];
    for s in &stages {
        let dbg = format!("{s:?}");
        assert!(!dbg.is_empty());
    }
}

#[test]
fn classification_variants_are_distinct() {
    assert_ne!(Classification::Inside, Classification::Outside);
    assert_ne!(
        Classification::OnBoundaryCooriented,
        Classification::OnBoundaryCrossing
    );
}

#[test]
fn point_classification_variants_are_distinct() {
    assert_ne!(PointClassification::Inside, PointClassification::Outside);
    assert_ne!(PointClassification::Inside, PointClassification::OnBoundary);
}

#[test]
fn bool_operation_variants_are_distinct() {
    assert_ne!(BoolOperation::Union, BoolOperation::Intersection);
    assert_ne!(BoolOperation::Union, BoolOperation::Subtraction);
    assert_ne!(BoolOperation::Intersection, BoolOperation::Subtraction);
}

// ── Gap 1 continued: trigger error paths through the public API ────────

#[test]
fn empty_brep_a_returns_degenerate_input() {
    let a = BRep::new();
    let b = BRep::unit_cube().expect("unit cube");
    let result = crate::boolean(BoolOperation::Union, a, b);
    assert!(result.is_err());
    assert!(
        matches!(result.unwrap_err(), BoolError::DegenerateInput(_)),
        "expected DegenerateInput for empty A"
    );
}

#[test]
fn empty_brep_b_returns_degenerate_input() {
    let a = BRep::unit_cube().expect("unit cube");
    let b = BRep::new();
    let result = crate::boolean(BoolOperation::Union, a, b);
    assert!(result.is_err());
    assert!(
        matches!(result.unwrap_err(), BoolError::DegenerateInput(_)),
        "expected DegenerateInput for empty B"
    );
}

#[test]
fn both_empty_breps_returns_degenerate_input() {
    let a = BRep::new();
    let b = BRep::new();
    let result = crate::boolean(BoolOperation::Intersection, a, b);
    assert!(result.is_err());
    assert!(matches!(result.unwrap_err(), BoolError::DegenerateInput(_)));
}

// ── Gap 4: boolean_ref and tracking context paths ──────────────────────

#[test]
fn boolean_ref_union_matches_boolean() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));

    let result_ref = crate::boolean_ref(BoolOperation::Union, &a, &b);
    assert!(
        result_ref.is_ok(),
        "boolean_ref union failed: {:?}",
        result_ref.err()
    );
    let brep_ref = result_ref.unwrap();

    // Also run the consuming version to compare face count.
    let result_owned = crate::boolean(BoolOperation::Union, a, b);
    assert!(result_owned.is_ok());
    let brep_owned = result_owned.unwrap();

    assert_eq!(
        brep_ref.faces.len(),
        brep_owned.faces.len(),
        "boolean_ref and boolean should produce same face count"
    );
}

#[test]
fn boolean_ref_subtraction_works() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));
    let result = crate::boolean_ref(BoolOperation::Subtraction, &a, &b);
    assert!(
        result.is_ok(),
        "boolean_ref subtraction failed: {:?}",
        result.err()
    );
}

#[test]
fn boolean_ref_intersection_works() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));
    let result = crate::boolean_ref(BoolOperation::Intersection, &a, &b);
    assert!(
        result.is_ok(),
        "boolean_ref intersection failed: {:?}",
        result.err()
    );
}

#[test]
fn boolean_ref_preserves_inputs() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));
    let a_faces_before = a.faces.len();
    let b_faces_before = b.faces.len();

    let _ = crate::boolean_ref(BoolOperation::Union, &a, &b);

    // Inputs must be unchanged after boolean_ref.
    assert_eq!(a.faces.len(), a_faces_before);
    assert_eq!(b.faces.len(), b_faces_before);
}

#[test]
fn boolean_ref_error_preserves_inputs() {
    let a = BRep::new();
    let b = BRep::unit_cube().expect("cube b");
    let a_verts = a.vertices.len();

    let result = crate::boolean_ref(BoolOperation::Union, &a, &b);
    assert!(result.is_err());

    // Input a is still intact.
    assert_eq!(a.vertices.len(), a_verts);
}

#[test]
fn boolean_succeeds() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));
    let result = crate::boolean(BoolOperation::Union, a, b);
    assert!(result.is_ok());
}

#[test]
fn a_boolean_named_by_matching_names_every_face() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));
    let minting = Minting::new(OperationId(42)).by_scheme(8);

    let result = crate::boolean_by_matching(BoolOperation::Union, a, b, minting);
    assert!(result.is_ok(), "boolean failed: {:?}", result.err());
    let brep = result.unwrap();

    // Every face in the result should have a name assigned.
    let named_count = brep.faces.iter().filter(|(_, f)| f.name.is_some()).count();
    assert_eq!(
        named_count,
        brep.faces.len(),
        "all result faces should be named "
    );
}

#[test]
fn disjoint_cubes_named_by_matching_name_every_face() {
    // Disjoint cubes follow the no-intersection shortcut, and are
    // named all the same.
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(5.0, 0.0, 0.0));
    let minting = Minting::new(OperationId(10)).by_scheme(8);

    let result = crate::boolean_by_matching(BoolOperation::Union, a, b, minting);
    assert!(result.is_ok());
    let brep = result.unwrap();

    // All faces should be named.
    let named_count = brep.faces.iter().filter(|(_, f)| f.name.is_some()).count();
    assert_eq!(named_count, brep.faces.len());
}

// ── Convenience wrapper tests ──────────────────────────────────────────

#[test]
fn ref_convenience_wrappers_work() {
    let a = BRep::unit_cube().expect("cube a");
    let b = translate(BRep::unit_cube().expect("cube b"), Vec3::new(0.5, 0.3, 0.2));
    assert!(crate::union_ref(&a, &b).is_ok());
    assert!(crate::intersection_ref(&a, &b).is_ok());
    assert!(crate::subtraction_ref(&a, &b).is_ok());
}

#[test]
fn owned_convenience_wrappers_work() {
    let mk = || {
        (
            BRep::unit_cube().expect("a"),
            translate(BRep::unit_cube().expect("b"), Vec3::new(0.5, 0.3, 0.2)),
        )
    };
    let (a, b) = mk();
    assert!(crate::union(a, b).is_ok());
    let (a, b) = mk();
    assert!(crate::intersection(a, b).is_ok());
    let (a, b) = mk();
    assert!(crate::subtraction(a, b).is_ok());
}

// §13.4 remediation hint tests live in `error_remediation_tests.rs`.
