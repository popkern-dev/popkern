//! The curves of one pair of faces, cut to the two.

use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::lenses::drop_shallow_lenses;
use super::trimmed::{Trimmed, trimmed};
use super::{Chain, ChainDeclined, PairTrims, Side};

/// Two faces their curves are cut to.
pub(crate) struct PairCutter<'a> {
    faces: [(&'a BRep, FaceHandle); 2],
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
            tolerance: *tolerance,
        }
    }

    /// Cuts `curves`, all the two surfaces meet in: what each keeps, in order.
    pub fn cut(&self, curves: &[&CurveOnSurface]) -> Result<Vec<Trimmed>, ChainDeclined> {
        if curves.is_empty() {
            return Ok(Vec::new());
        }
        let [a, b] = self.faces.map(|(brep, face)| Side::of(brep, face));
        let (Some(a), Some(b)) = (a, b) else {
            return Err(ChainDeclined::NoBoundary);
        };
        let sides = [a, b];
        let trims = PairTrims::of(sides, &self.tolerance);
        let mut trims = trims.ok_or(ChainDeclined::NoBoundary)?;
        trims.touch_at_ends(curves, sides, self.tolerance.linear_reach());
        let cut = |trims: &PairTrims| -> Result<Vec<Chain>, ChainDeclined> {
            let chain = |c: &&CurveOnSurface| Chain::of(c, sides, trims, &self.tolerance);
            curves.iter().map(chain).collect()
        };
        let mut chains = cut(&trims)?;
        // Each round shares one place more of the few the curves end at.
        while trims.share_places((curves, &chains), sides, &self.tolerance) {
            chains = cut(&trims)?;
        }
        let kept =
            |(curve, chain): (&&CurveOnSurface, &Chain)| trimmed(curve, chain, sides, &trims);
        let mut kept: Vec<Trimmed> = curves.iter().zip(&chains).map(kept).collect();
        drop_shallow_lenses((&mut kept, curves), sides, self.tolerance.linear_reach());
        Ok(kept)
    }
}
