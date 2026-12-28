//! Section operation: compute intersection curves between two bodies
//! without creating a new solid.
//!
//! The output is a set of curves (and possibly surface patches for
//! coincident regions) embedded in 3D. Used for interference analysis,
//! cross-section visualization, and as a building block for full booleans.

use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::meeting_curves::meetings;
use crate::error::BoolError;

/// Result of a section operation.
#[derive(Debug)]
pub struct SectionResult {
    /// Intersection curves between the two bodies.
    pub curves: Vec<SectionCurve>,
    /// Number of face pairs tested.
    pub pairs_tested: usize,
}

/// A single curve from a section operation.
#[derive(Debug, Clone)]
pub struct SectionCurve {
    /// The intersection curve with UV data on both surfaces.
    pub curve: CurveOnSurface,
    /// Face from body A that this curve lies on.
    pub face_a: FaceHandle,
    /// Face from body B that this curve lies on.
    pub face_b: FaceHandle,
}

/// Compute the section (intersection curves) between two bodies.
///
/// Returns all intersection curves without creating a new solid.
/// This is the intersection phase of a boolean without the
/// imprint/classify/assemble stages.
///
/// # Errors
///
/// [`BoolError::IntersectionFailed`] or [`BoolError::CurveNotCut`] naming the
/// two faces whose curve could not be found.
pub fn section(a: &BRep, b: &BRep) -> Result<SectionResult, BoolError> {
    let (met, pairs_tested) = meetings(a, b, &Tolerance::default())?;
    let curves = met.into_iter().map(|m| SectionCurve {
        curve: m.curve,
        face_a: m.faces.0,
        face_b: m.faces.1,
    });
    Ok(SectionResult {
        curves: curves.collect(),
        pairs_tested,
    })
}
