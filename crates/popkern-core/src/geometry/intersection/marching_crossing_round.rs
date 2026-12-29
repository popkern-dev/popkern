//! Traces that go nowhere: round a touch, or beside a tangent crossing.

use super::MarchSample;
use super::marching_crossing::{Crossing, Window};
use super::marching_crossing_contact::{NEAR_TANGENT, clear_of_touches, contact_near, touch_zone};
use crate::geometry::intersection::contact_classify::SurfaceContactKind;
use crate::geometry::surface::{SurfaceEval as _, SurfaceGeometry};

impl Crossing<'_> {
    /// Whether `samples`, a whole trace, never left the zone of a touch
    /// beside their first: a point, however the trace ended.
    pub(super) fn round_a_touch(&self, samples: &[MarchSample]) -> bool {
        self.round_a(samples, SurfaceContactKind::is_touch)
    }

    /// Whether `samples`, a whole trace no window cut, never left the zone of
    /// a tangent crossing: the crossing over again. (Two ellipsoids turned
    /// about their axis cross four times at its ends: followed from beside
    /// one, two scraps under 2e-6 long came with their four arcs, BB-O 1451.)
    pub(super) fn round_a_crossing(&self, samples: &[MarchSample]) -> bool {
        self.round_a(samples, SurfaceContactKind::is_crossing)
    }

    /// Whether `samples` never left the zone of a contact of `kind` beside
    /// their first.
    fn round_a(&self, samples: &[MarchSample], kind: fn(&SurfaceContactKind) -> bool) -> bool {
        let Some(first) = samples.first() else {
            return false;
        };
        // Read at the scale of the faces, not of a trace gone nowhere, nor
        // of a chart's row beside its pole: a face is as wide there as it is
        // across its middle (BB-I 7271, a touch on a ball's pole).
        let middle = |(lo, hi): (f64, f64)| 0.5 * (lo + hi);
        let across = |(s, w): (&SurfaceGeometry, Window), (u, v): (f64, f64)| {
            let speeds = |u: f64, v: f64| {
                let (du, dv) = s.first_partials(u, v);
                [du.length(), dv.length()].map(|x| if x.is_finite() { x } else { 0.0 })
            };
            let here = speeds(u, v);
            let (along, over) = (speeds(u, middle(w.1))[0], speeds(middle(w.0), v)[1]);
            let widths = [
                (w.0.1 - w.0.0) * here[0].max(along),
                (w.1.1 - w.1.0) * here[1].max(over),
            ];
            let finite = widths.into_iter().filter(|x| x.is_finite() && *x > 0.0);
            finite.fold(f64::INFINITY, f64::min)
        };
        let faces =
            across(self.s1, (first.u1, first.v1)).min(across(self.s2, (first.u2, first.v2)));
        if !faces.is_finite() {
            return false;
        }
        if clear_of_touches((self.s1.0, self.s2.0), first, faces, self.tolerance) {
            return false;
        }
        let scales = (faces / 16.0, NEAR_TANGENT);
        let touch = contact_near(self.s1, self.s2, first, scales, self.tolerance)
            .filter(|c| kind(&c.classification.kind));
        let zone = touch
            .as_ref()
            .and_then(|c| Some((c.point, touch_zone(c, self.tolerance)?)));
        zone.is_some_and(|(at, zone)| samples.iter().all(|s| s.point.distance_to(&at) <= zone))
    }
}

#[cfg(test)]
#[path = "marching_crossing_round_tests.rs"]
mod tests;
