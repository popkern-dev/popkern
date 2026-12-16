//! An undecided contact declines unless a record of its face pair
//! carries it (audit G1). Recorded failing state: before the decline,
//! the face-pair pass kept only tangent points and the undecided
//! contact was dropped, the boolean deciding as if the faces never met
//! there (`decline_uncarried` had no input to read).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::FaceHandle;

use super::decline_uncarried;
use crate::error::BoolError;
use crate::intersect::{EndpointBoundaryType, IntersectionRecord};
use crate::parallel::ff_parallel::ff_parallel_contacts::FaceContact;

fn line(a: Point3, b: Point3) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![a, b],
        weights: vec![1.0, 1.0],
    }
}

fn record(face_a: FaceHandle, face_b: FaceHandle, a: Point3, b: Point3) -> IntersectionRecord {
    let uv = line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    IntersectionRecord {
        face_a,
        face_b,
        curve: CurveOnSurface {
            curve_3d: line(a, b),
            curve_uv1: uv.clone(),
            curve_uv2: uv,
            is_closed: false,
        },
        is_tangent: false,
        is_coincident: false,
        start_boundary: EndpointBoundaryType::OnEdgeA,
        end_boundary: EndpointBoundaryType::OnEdgeA,
        residue_owner_a: None,
    }
}

/// Two distinct face handles.
fn faces() -> (FaceHandle, FaceHandle) {
    let mut map: slotmap::SlotMap<FaceHandle, ()> = slotmap::SlotMap::with_key();
    (map.insert(()), map.insert(()))
}

fn contact(
    face_a: FaceHandle,
    face_b: FaceHandle,
    at: Point3,
) -> (
    FaceContact,
    popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason,
) {
    let held = FaceContact {
        face_a,
        face_b,
        point: at,
        uv_a: (0.0, 0.0),
        uv_b: (0.0, 0.0),
        gap: 0.0,
        side: None,
    };
    (
        held,
        popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason::RingNotConverged,
    )
}

#[test]
fn an_undecided_contact_no_record_carries_declines() {
    let tol = Tolerance::default();
    let (fa, fb) = faces();
    let at = Point3::new(0.5, 0.0, 0.0);
    let undecided = [contact(fa, fb, at)];
    let declined = decline_uncarried(&undecided, &[], &tol).expect("declines");
    match declined.error {
        Some(BoolError::UndecidedContact {
            location, faces, ..
        }) => {
            assert!(location.distance_to(&at) < 1e-12);
            assert_eq!(faces, (fa, fb));
        }
        other => panic!("{other:?}"),
    }
    // A record of another face pair through the point does not carry it.
    let other_pair = [record(
        fb,
        fa,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
    )];
    assert!(decline_uncarried(&undecided, &other_pair, &tol).is_some());
}

#[test]
fn a_record_of_its_pair_through_the_point_carries_it() {
    let tol = Tolerance::default();
    let (fa, fb) = faces();
    let undecided = [contact(fa, fb, Point3::new(0.5, 0.0, 0.0))];
    let through = [record(
        fa,
        fb,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
    )];
    assert!(decline_uncarried(&undecided, &through, &tol).is_none());
    // Beyond the reach it no longer does.
    let beside = [record(
        fa,
        fb,
        Point3::new(0.0, 1e-3, 0.0),
        Point3::new(1.0, 1e-3, 0.0),
    )];
    assert!(decline_uncarried(&undecided, &beside, &tol).is_some());
}
