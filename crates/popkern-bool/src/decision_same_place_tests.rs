//! The lines of the records about faces that are one place.

use super::*;

pub(super) fn cases() -> Vec<(BoolDecision, String)> {
    let at = contact(1.0);
    vec![
        (
            BoolDecision::TraceInSharedArea {
                faces: Default::default(),
                at: at.location,
            },
            format!(
                "TraceInSharedArea faces {:?} {:?} at {:?}",
                popkern_core::topology::FaceHandle::default(),
                popkern_core::topology::FaceHandle::default(),
                at.location
            ),
        ),
        (
            BoolDecision::SamePlaceInPart {
                faces: Default::default(),
                within: at.location,
                beyond: at.location,
            },
            format!(
                "SamePlaceInPart faces {:?} {:?} one at {:?} apart at {:?}",
                popkern_core::topology::FaceHandle::default(),
                popkern_core::topology::FaceHandle::default(),
                at.location,
                at.location
            ),
        ),
        (
            BoolDecision::GapClosed(crate::coincidence::Fitted {
                operands: (0, 1),
                kept: FaceHandle::default(),
                brought: FaceHandle::default(),
                gap: 5e-6,
                at: Point3::new(0.0, 0.0, 0.0),
            }),
            format!(
                "GapClosed faces {:?} {:?} gap 5.000e-6 at {:?}",
                FaceHandle::default(),
                FaceHandle::default(),
                Point3::new(0.0, 0.0, 0.0)
            ),
        ),
        (
            BoolDecision::SamePlaceCut {
                faces: Default::default(),
                gap: 8.0e-9,
            },
            format!(
                "SamePlaceCut faces {:?} {:?} gap 8.000e-9",
                popkern_core::topology::FaceHandle::default(),
                popkern_core::topology::FaceHandle::default()
            ),
        ),
    ]
}
