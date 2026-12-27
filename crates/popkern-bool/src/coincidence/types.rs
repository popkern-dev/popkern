//! Which faces of two bodies are one place.

use popkern_core::answer::Answer;
use popkern_core::geometry::same_place::SamePlaceRung;
use popkern_core::topology::FaceHandle;

/// Orientation relationship between two coincident faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CoincidenceOrientation {
    /// Face normals point in the same direction.
    Same,
    /// Face normals point in opposite directions.
    Opposite,
}

/// Two faces that are one place over the area both cover.
#[derive(Debug, Clone)]
pub struct FaceOverlap {
    /// Face from body A.
    pub face_a: FaceHandle,
    /// Face from body B.
    pub face_b: FaceHandle,
    /// Normal orientation relationship; undecided when nothing tells a
    /// face's material side.
    pub orientation: Answer<CoincidenceOrientation>,
    /// The widest gap between them: a bound, or the widest measured.
    pub gap: f64,
    /// How that was found.
    pub found: SamePlaceRung,
}

/// The pairs of faces of two bodies that are one place, decided once before
/// any pair is solved and read by every stage after.
#[derive(Debug, Clone, Default)]
pub struct CoincidenceMap {
    /// The pairs.
    pub face_overlaps: Vec<FaceOverlap>,
}

impl CoincidenceMap {
    /// Whether no two faces are one place.
    pub fn is_empty(&self) -> bool {
        self.face_overlaps.is_empty()
    }

    /// Whether a face of A and a face of B are one place.
    pub fn holds(&self, face_a: FaceHandle, face_b: FaceHandle) -> bool {
        self.face_overlaps
            .iter()
            .any(|o| o.face_a == face_a && o.face_b == face_b)
    }
}
