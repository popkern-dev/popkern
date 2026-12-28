//! The curves of one pair of faces, cut to the two.

use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::trimmed::{Trimmed, trimmed};
use super::{ChainDeclined, PairTrims, Side};

/// Two faces their curves are cut to; their boundaries are read at the first
/// curve and kept for the rest.
pub(crate) struct PairCutter<'a> {
    faces: [(&'a BRep, FaceHandle); 2],
    trims: Option<PairTrims>,
    tolerance: Tolerance,
}

impl<'a> PairCutter<'a> {
    pub fn new(
        a: (&'a BRep, FaceHandle),
        b: (&'a BRep, FaceHandle),
        tolerance: &Tolerance,
    ) -> Self {
        Self {
            faces: [a, b],
            trims: None,
            tolerance: *tolerance,
        }
    }

    /// Cuts `curve`, on the surfaces of both faces.
    pub fn cut(&mut self, curve: &CurveOnSurface) -> Result<Trimmed, ChainDeclined> {
        let [a, b] = self.faces.map(|(brep, face)| Side::of(brep, face));
        let (Some(a), Some(b)) = (a, b) else {
            return Err(ChainDeclined::NoBoundary);
        };
        let trims = match self.trims.take() {
            Some(trims) => trims,
            None => PairTrims::of([a, b], &self.tolerance).ok_or(ChainDeclined::NoBoundary)?,
        };
        trimmed(curve, [a, b], self.trims.insert(trims), &self.tolerance)
    }
}

/// The pieces of one curve both faces keep.
pub(crate) fn cut_to_faces(
    a: (&BRep, FaceHandle),
    b: (&BRep, FaceHandle),
    curve: &CurveOnSurface,
    tolerance: &Tolerance,
) -> Result<Vec<CurveOnSurface>, ChainDeclined> {
    Ok(PairCutter::new(a, b, tolerance).cut(curve)?.kept)
}
