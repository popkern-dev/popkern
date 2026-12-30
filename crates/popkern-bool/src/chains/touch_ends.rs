//! The place the arms of one touch end on, one for all of them.
//!
//! Whether an arm's end is one with a place on an edge beside it is read off
//! that arm ([`super::ends`], [`super::reading`]), and a micron from the edge
//! the answer hangs on how the arm runs: one hugged the edge and ended on it,
//! the other three ended on the touch, and the piece between the two places
//! had one face only (corpus CW-V 7070). The arms end at one point: where one
//! of them can't be told from the edge's place, that place is the end of all.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::tolerance::Tolerance;

use super::face_trim::Meeting;
use super::leeway::Leeway;
use super::{Chain, CutKind, PairTrims, Side};

/// How many times the way from the touch to the place the arms cross the
/// edge within: a shallow arm crosses it farther along than the touch stands.
const ALONG: f64 = 4.0;

/// A touch some curves end at and the place on a boundary it is one with.
#[derive(Debug, Clone, Copy)]
pub(super) struct TouchEnd {
    /// Where the curves end.
    end: Point3,
    /// Where they are cut to end.
    pub place: Meeting,
    /// How near `place` a point of such a curve is at it.
    within: f64,
}

impl TouchEnd {
    /// Whether `p`, on a curve that ends here, is at the place.
    pub fn holds(&self, p: &Point3) -> bool {
        self.place.point.distance_to(p) <= self.within
    }
}

/// One end of an open curve and the cut its chain put there.
struct ArmEnd<'a> {
    curve: &'a CurveOnSurface,
    at: Point3,
    place: Option<Meeting>,
}

impl PairTrims {
    /// The touch `end` is at, if its curves share a place.
    pub fn touch_end(&self, end: &Point3, reach: f64) -> Option<TouchEnd> {
        let mut at = self.touch_ends.iter().copied();
        at.find(|t| t.end.distance_to(end) <= reach)
    }

    /// Finds the touches whose arms `chains` cut to end on different places,
    /// one of them on an edge, and gives each that place. Whether there are
    /// any not known before: the curves are then cut again.
    pub fn share_places(
        &mut self,
        (curves, chains): (&[&CurveOnSurface], &[Chain]),
        sides: [Side<'_>; 2],
        tolerance: &Tolerance,
    ) -> bool {
        let reach = tolerance.linear_reach();
        let ends: Vec<ArmEnd<'_>> = curves
            .iter()
            .zip(chains)
            .filter(|(curve, _)| !curve.is_closed)
            .flat_map(|(curve, chain)| arm_ends(curve, chain, reach))
            .collect();
        let known = self.touch_ends.len();
        for moved in &ends {
            let Some(place) = moved.place else {
                continue;
            };
            let arms = || ends.iter().filter(|e| e.at.distance_to(&moved.at) <= reach);
            let one = |e: &ArmEnd<'_>| {
                let same = |p: Meeting| p.point.distance_to(&place.point) <= reach;
                e.place.is_none_or(same)
            };
            let differ = arms().any(|e| e.place.is_none());
            if !differ || !arms().all(one) || self.touch_end(&moved.at, reach).is_some() {
                continue;
            }
            let most = arms().map(|e| {
                let leeway = Leeway::of(e.curve, sides, self.size, tolerance);
                leeway.most(leeway.place(&place.point))
            });
            let along = ALONG * moved.at.distance_to(&place.point);
            self.touch_ends.push(TouchEnd {
                end: moved.at,
                place,
                within: most.fold(0.0, f64::max).min(along) + reach,
            });
        }
        self.touch_ends.len() > known
    }
}

/// The two ends of an open curve, each with the place its chain ends on where
/// that is not the curve's own end.
fn arm_ends<'a>(curve: &'a CurveOnSurface, chain: &Chain, reach: f64) -> Vec<ArmEnd<'a>> {
    let (t0, t1) = curve.curve_3d.parameter_range();
    let cuts = [(t0, chain.cuts.first()), (t1, chain.cuts.last())];
    let end = |(t, cut): (f64, Option<&super::Cut>)| {
        let at = curve.curve_3d.point_at(t);
        let place = cut.and_then(|cut| {
            let corner = match cut.kind {
                CutKind::Corner => true,
                CutKind::Edge => false,
                CutKind::End | CutKind::Found => return None,
            };
            let point = cut.point;
            (point.distance_to(&at) > reach).then_some(Meeting::at(point, corner))
        });
        ArmEnd { curve, at, place }
    };
    cuts.map(end).into()
}
