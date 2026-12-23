//! The ladders of a fillet corner, and which rungs a request gives them.
//!
//! [`CornerOrders::of`] is the one place the corner-cap preference, its
//! strictness, the continuity asked for and a user setback decide what is
//! tried and in which order.

use popkern_core::attempt::Budget;

use crate::types::{
    BridgeBow, ContinuityLevel, CornerCapPreference, CornerConstruction, SetbackFitBorder,
    SetbackFitMode,
};

popkern_core::ladder! {
    /// How a corner where fillets meet is closed.
    pub(crate) enum CornerRung: "fillet corner" {
        /// The apex built straight from the fillets' own boundary.
        DirectApex => "direct apex",
        /// The rounds set back from the corner and one cap over the gap.
        SetbackCaps => "setback caps",
        /// The corner cut off along the fillets' ends and the cut covered.
        CutAndCover => "corner cut and covered",
        /// The fillets run on until they meet.
        Mitre => "mitre",
    }
}

popkern_core::ladder! {
    /// The cap over a corner whose rounds are set back.
    pub(crate) enum CapRung: "setback cap" {
        /// The bi-quintic polar cap.
        Kp20 => "KP20 cap",
        /// The rolling ball at rest, where the rounds carry one.
        RollingBall => "rolling ball",
        /// A cap fitted to the boundary ([`FitRung`]).
        Fitted => "fitted cap",
    }
}

popkern_core::ladder! {
    /// The fitted caps: the fairest serves, so none is weaker by its
    /// place. Each is a fit mode on a border.
    pub(crate) enum FitRung: "fitted cap", equal {
        /// Curvature-weighted, the corners border.
        CurvatureCorners => "curvature-weighted on the corners border",
        /// Tangent, the corners border.
        TangentCorners => "tangent on the corners border",
        /// Tangent with corner cells, the corners border.
        CellsCorners => "corner cells on the corners border",
        /// Curvature-weighted, the bridged border.
        CurvatureBridged => "curvature-weighted on the bridged border",
        /// Tangent, the bridged border.
        TangentBridged => "tangent on the bridged border",
        /// Tangent with corner cells, the bridged border.
        CellsBridged => "corner cells on the bridged border",
        /// Tangent, bridges bowed flat.
        TangentFlat => "tangent on flat-bowed bridges",
        /// Tangent with corner cells, bridges bowed flat.
        CellsFlat => "corner cells on flat-bowed bridges",
        /// Tangent, bridges bowed round.
        TangentRound => "tangent on round-bowed bridges",
        /// Tangent with corner cells, bridges bowed round.
        CellsRound => "corner cells on round-bowed bridges",
        /// Corner-patched, the bridged border.
        PatchedBridged => "corner patches on the bridged border",
        /// Corner-patched, bridges bowed flat.
        PatchedFlat => "corner patches on flat-bowed bridges",
        /// Corner-patched, bridges bowed round.
        PatchedRound => "corner patches on round-bowed bridges",
    }
}

popkern_core::ladder! {
    /// The surface over a cut corner.
    pub(crate) enum SurfaceRung: "corner surface" {
        /// Polyhedral-net splines.
        Pns => "polyhedral-net spline",
        /// Rational Gregory patches, one per side.
        RationalGregory => "rational Gregory patches",
        /// The one patch the cut was given: for fewer than five sides.
        BasePatch => "base patch",
    }
}

impl FitRung {
    /// The fit mode and the border it runs on.
    pub(crate) fn mode_and_border(self) -> (SetbackFitMode, SetbackFitBorder) {
        use SetbackFitBorder::{BowedBridges, Bridged, Corners};
        use SetbackFitMode::{
            CurvatureWeighted, Tangent, TangentCornerCells, TangentCornerPatched,
        };
        let (flat, round) = (
            BowedBridges(BridgeBow::Flat),
            BowedBridges(BridgeBow::Round),
        );
        match self {
            Self::CurvatureCorners => (CurvatureWeighted, Corners),
            Self::TangentCorners => (Tangent, Corners),
            Self::CellsCorners => (TangentCornerCells, Corners),
            Self::CurvatureBridged => (CurvatureWeighted, Bridged),
            Self::TangentBridged => (Tangent, Bridged),
            Self::CellsBridged => (TangentCornerCells, Bridged),
            Self::TangentFlat => (Tangent, flat),
            Self::CellsFlat => (TangentCornerCells, flat),
            Self::TangentRound => (Tangent, round),
            Self::CellsRound => (TangentCornerCells, round),
            Self::PatchedBridged => (TangentCornerPatched, Bridged),
            Self::PatchedFlat => (TangentCornerPatched, flat),
            Self::PatchedRound => (TangentCornerPatched, round),
        }
    }

    /// The fits a request of `continuity` admits, best first:
    /// curvature-weighted ones only for a G2 request, and none on the
    /// corners border with a user setback, whose strips end at the
    /// crossings there.
    ///
    /// Every star mode runs on the corners border, then on the bridged
    /// one (PK-618), then the tangent modes on the flat and then the
    /// round bowed bridges; then the corner-patched fit on each border
    /// but the first (PK-619). A later attempt runs only while every
    /// earlier fit is past the fairness bound, so a star cap fair on any
    /// border is never traded for the patched cap's extra seams
    /// (measured: pyramid-4 h3 wide G2 served the patched cap on the
    /// bridged border at 3.46 / r_min, before the flat bow's star at
    /// 1.79). The corner-patched fit never served on the corners border,
    /// nor a curvature-weighted one on bowed bridges, in the 160-row
    /// census, so neither is listed.
    pub(crate) fn order(continuity: ContinuityLevel, user_setback: bool) -> Vec<Self> {
        Self::ALL
            .into_iter()
            .filter(|rung| {
                let (mode, border) = rung.mode_and_border();
                (mode != SetbackFitMode::CurvatureWeighted || continuity == ContinuityLevel::G2)
                    && !(user_setback && border == SetbackFitBorder::Corners)
            })
            .collect()
    }
}

impl SurfaceRung {
    /// The surfaces a cut corner of `sides` may take. A corner of five or
    /// more is tiled whole or not at all (PK-089): one patch over it
    /// misrepresents the tiling.
    pub(crate) fn order(sides: usize) -> &'static [Self] {
        if sides >= 5 {
            &[Self::Pns, Self::RationalGregory]
        } else {
            &Self::ALL
        }
    }
}

/// What a request says about how its corners are closed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct CornerAsk {
    /// The construction preferred, and whether another may stand in.
    pub cap: CornerCapPreference,
    /// The continuity asked for.
    pub continuity: ContinuityLevel,
    /// Whether the user set the rounds' setback here.
    pub user_setback: bool,
}

/// The rungs a request gives a corner's ladders.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct CornerOrders {
    /// The caps, best first; empty where the request rules them out. A
    /// fitted cap listed again stands against the KP20 cap that ran after
    /// the first ones declined.
    pub caps: Vec<CapRung>,
    /// The fitted caps, in the order they are tried.
    pub fits: Vec<FitRung>,
    /// No other construction may stand in for the caps.
    pub strict: bool,
}

impl CornerOrders {
    /// The orders for `ask`.
    pub(crate) fn of(ask: CornerAsk) -> Self {
        use CapRung::{Fitted, Kp20, RollingBall};
        let strict = ask.user_setback || ask.cap.declines_when_unavailable();
        let caps = match ask.cap.construction {
            CornerConstruction::Classic => vec![],
            // Only the fits honour a user's stations.
            CornerConstruction::Setback if ask.user_setback && ask.cap.strict => vec![],
            _ if ask.user_setback => vec![Fitted],
            CornerConstruction::Fitted if strict => vec![Fitted],
            CornerConstruction::Fitted => vec![Fitted, Kp20, Fitted],
            CornerConstruction::Setback if strict => vec![Kp20],
            CornerConstruction::Setback => vec![Kp20, Fitted],
            CornerConstruction::RollingBall => vec![RollingBall, Kp20, Fitted],
            // The ball is G1 to its rounds.
            CornerConstruction::Auto if ask.continuity == ContinuityLevel::G2 => {
                vec![Kp20, Fitted]
            }
            CornerConstruction::Auto => vec![Kp20, RollingBall, Fitted],
        };
        Self {
            caps,
            fits: FitRung::order(ask.continuity, ask.user_setback),
            strict,
        }
    }

    /// The attempts one corner of `sides` can make at most: every rung of
    /// its ladders, the fits once for each place they are listed and once
    /// more behind a KP20 cap that folds. Spending more is a bug.
    pub(crate) fn budget(&self, sides: usize) -> Budget {
        let fits = 1 + self.caps.iter().filter(|c| **c == CapRung::Fitted).count();
        Budget::new(
            CornerRung::ALL.len()
                + self.caps.len()
                + fits * self.fits.len()
                + SurfaceRung::order(sides).len(),
        )
    }
}

#[cfg(test)]
#[path = "corner_ladders_tests.rs"]
mod tests;
