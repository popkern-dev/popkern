//! Which place a curve ends on.
//!
//! The arms of a tangent crossing end at the point the two surfaces touch in,
//! and an edge or a seam running by a tenth of a micron from it meets the
//! other surface at a point of its own. The surfaces lie 1e-15 of each other
//! from the one to the other: nothing tells the two apart. Kept as two, the
//! arms crossed the seam beside the point they meet in, edges a few hundredths
//! of a micron long ran between, and the body touched itself at both. The
//! place on the edge is on both faces and on the edge, so the arms end there.

use popkern_core::geometry::curve_on_surface::CurveOnSurface;

use super::face_trim::Meeting;
use super::leeway::Leeway;
use super::{Chain, CutKind, PairTrims};

/// Places between an end and a cut read to tell whether they are one.
const BETWEEN: usize = 8;

impl Chain {
    /// Puts each end of an open curve on the place a boundary or a seam meets
    /// the other surface at, where the curve ending there can't be told from
    /// it and it is the only such place. The cuts at that place the curve
    /// never leaves it for are the end; a curve that never leaves it at all is
    /// the place, and has one cut.
    pub(super) fn settle_ends(
        &mut self,
        curve: &CurveOnSurface,
        leeway: &Leeway<'_>,
        trims: &PairTrims,
    ) {
        for last in [false, true] {
            let ends = self.cuts.iter().filter(|c| c.kind == CutKind::End);
            let end = match last {
                false => ends.min_by(|a, b| a.t.total_cmp(&b.t)),
                true => ends.max_by(|a, b| a.t.total_cmp(&b.t)),
            };
            let Some(t) = end.map(|c| c.t).filter(|_| !curve.is_closed) else {
                return;
            };
            let touch = trims.touch_end(&leeway.point(t), leeway.reach);
            let shared = touch.map(|touch| touch.place);
            let Some(place) = shared.or_else(|| only_place(t, leeway, trims)) else {
                continue;
            };
            let standing = leeway.place(&place.point);
            let stays = |s: f64| {
                (0..=BETWEEN).all(|k| {
                    let at = t + (s - t) * k as f64 / BETWEEN as f64;
                    touch.is_some_and(|touch| touch.holds(&leeway.point(at)))
                        || leeway.passes(at, &place.point, standing)
                })
            };
            self.touches.extend(touch);
            self.cuts.retain(|c| c.t == t || !stays(c.t));
            for cut in self.cuts.iter_mut().filter(|c| c.t == t) {
                cut.point = place.point;
                cut.of = None;
                cut.kind = match place.corner {
                    true => CutKind::Corner,
                    false => CutKind::Edge,
                };
            }
        }
    }
}

/// The one place a boundary or a seam of either face meets the other's surface
/// that the curve at `t` can't be told from; none where there are more.
fn only_place(t: f64, leeway: &Leeway<'_>, trims: &PairTrims) -> Option<Meeting> {
    let mut found: Option<Meeting> = None;
    let end = leeway.point(t);
    for (k, trim) in trims.trims.iter().enumerate() {
        // An edge that dips through the other surface by less than the
        // resolution touches it, at one place; a curve that ends on the
        // surface's own edge ends at either side of the dip (PW-V 10437).
        let rests = |m: &&Meeting| {
            leeway.passes(t, &m.point, leeway.place(&m.point))
                || trim.rests_between(&end, &m.point, leeway.surface(1 - k), leeway.reach)
        };
        let crossed = |m: &&Meeting| leeway.passes(t, &m.point, leeway.place(&m.point));
        let edges = trim.meetings.iter().filter(rests);
        let seams = trim.seam_meetings.iter().filter(crossed);
        for m in edges.chain(seams) {
            match found {
                Some(f) if f.point.distance_to(&m.point) > leeway.reach => return None,
                Some(f) if f.corner => {}
                _ => found = Some(*m),
            }
        }
    }
    found
}
