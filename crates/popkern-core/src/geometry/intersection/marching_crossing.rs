//! Marching through a tangent crossing (tangency design §4.8, W3c): two
//! surfaces tangent at a point with relative curvature of both signs meet
//! in two branches crossing there, and the intersection's Jacobian is
//! singular at the point. Stepping by the normals' cross product, the
//! march slowed to the tolerance and traced residual noise round the
//! point: records of fragments a fraction of a millimetre long, and the
//! booleans' cellular results invalid (the W1.3 corpus's V cells, its
//! largest failure class). The crossing is a node of the intersection:
//! a march approaching one ends its trace with a sample at the exact
//! crossing (`contact_discovery::contact_from`, classified
//! `CrossingPoint`), and the seed loop starts each branch half from it
//! (`crossing_departures`), a sample past the zone where the surfaces lie
//! within the tolerance of each other (`√(2·tol / min|λ|)`, the relative
//! curvature's eigenvalues) solved from parameters projected there.
//! Marching on through the crossing instead let a second branch's march
//! run back over the first's approach: duplicate spans, records parallel
//! within 1e-9 (a cone and a frustum crossing at their tangency).

use super::marching_crossing_contact::{
    NEAR_TANGENT, clear_of_touches, contact_near, crossing_near, crossing_of, normals_sine,
    sample_at, touch_zone,
};
use super::marching_newton::march_project_with_iters;
use super::marching_rebranch::march_periods;
use super::marching_rules::Holds;
use super::marching_settle::settled;
use super::marching_step::on_windows;
use super::{MarchEnd, MarchSample};
use crate::geometry::Vec3;
use crate::geometry::chart::jacobian::reached_from;
use crate::geometry::intersection::contact_classify::SurfaceContactKind;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv_near;
use crate::tolerance::Tolerance;

/// One march's surfaces, windows and tolerance.
pub(super) struct Crossing<'a> {
    s1: (&'a SurfaceGeometry, Window),
    s2: (&'a SurfaceGeometry, Window),
    tolerance: &'a Tolerance,
    /// The way left to travel before a crossing is searched for again: to
    /// the reach of the contact the last search found.
    wait: std::cell::Cell<f64>,
}

/// What a march has come to.
enum Ahead {
    /// A tangent crossing: the sample at it and its zone.
    Crossing(MarchSample, f64),
    /// A touch, within its zone: its place and the zone.
    Touch(crate::geometry::Point3, f64),
}

/// A parameter window.
pub(super) type Window = ((f64, f64), (f64, f64));

impl<'a> Crossing<'a> {
    pub(super) fn new(
        s1: (&'a SurfaceGeometry, Window),
        s2: (&'a SurfaceGeometry, Window),
        tolerance: &'a Tolerance,
    ) -> Self {
        Self {
            s1,
            s2,
            tolerance,
            wait: std::cell::Cell::new(0.0),
        }
    }

    /// Push `sample` (reached from `samples`' last, its step's direction
    /// `fallback` when the two coincide) and, when a crossing lies just
    /// ahead, the sample at it: the trace ends there, at the node. One that
    /// has only been round a touch ends too (`MarchEnd::Touch`).
    /// The crossing is searched only where the normals' sine falls
    /// toward zero within reach (`approaching`): the search is a Newton
    /// over closest points, and run at every near-tangent step it held
    /// a ball and a NURBS sheet past ten minutes.
    ///
    /// A step may be longer than the way there: past the crossing the sine
    /// rises again and nothing lies ahead. The normals' cross product then
    /// runs the other way along it, and the crossing is looked for from where
    /// the step set out. Unseen, a march back from a departure went over onto
    /// the arm across, turned there and came back, and the arms had a loop two
    /// zones long between them (corpus SR-V 14331).
    pub(super) fn push(
        &self,
        samples: &mut Vec<MarchSample>,
        sample: MarchSample,
        fallback: Vec3,
        step: f64,
    ) -> Option<MarchEnd> {
        if let Some(prev) = samples.last()
            && self.passed_over(prev, &sample)
            && let Some(travel) = (sample.point - prev.point).normalized()
            && let far = 0.25 * sample.point.distance_to(&prev.point)
            && let Some((at, zone)) = self.crossing_ahead(prev, travel, far.max(step))
        {
            self.arrive(samples, at, zone, step);
            return Some(MarchEnd::Node);
        }
        let ahead = match samples.last() {
            Some(prev) if self.waited(prev, &sample) && self.approaching(prev, &sample, step) => {
                let travel = (sample.point - prev.point).normalized().unwrap_or(fallback);
                self.ahead(&sample, travel, step)
            }
            _ => None,
        };
        samples.push(sample);
        match ahead? {
            Ahead::Crossing(at, zone) => {
                drop_overshoot(samples, &at);
                self.arrive(samples, at, zone, step);
                Some(MarchEnd::Node)
            }
            Ahead::Touch(at, zone) => samples
                .iter()
                .all(|s| s.point.distance_to(&at) <= zone)
                .then_some(MarchEnd::Touch),
        }
    }

    /// Whether `samples`, a whole trace, never left the zone of a touch
    /// beside their first: a point, however the trace ended.
    pub(super) fn round_a_touch(&self, samples: &[MarchSample]) -> bool {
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
            .filter(|c| c.classification.kind.is_touch());
        let zone = touch
            .as_ref()
            .and_then(|c| Some((c.point, touch_zone(c, self.tolerance)?)));
        zone.is_some_and(|(at, zone)| samples.iter().all(|s| s.point.distance_to(&at) <= zone))
    }

    /// Whether the march, stepping from `prev` to `sample`, has covered the
    /// way to the last contact found. Searched again at every step on the
    /// way, one crossing met by hundreds of traces cost a scene its whole
    /// minute (QW-V 20370, PK-1402).
    fn waited(&self, prev: &MarchSample, sample: &MarchSample) -> bool {
        let left = self.wait.get() - sample.point.distance_to(&prev.point);
        self.wait.set(left.max(0.0));
        left <= 0.0
    }

    /// Whether a step from `prev` to `sample`, near tangent all the way, went
    /// over a crossing: the normals' cross product, which runs along a curve
    /// one way until it passes one, turned round.
    fn passed_over(&self, prev: &MarchSample, sample: &MarchSample) -> bool {
        let across = |s: &MarchSample| {
            let n1 = self.s1.0.normal_at(s.u1, s.v1).normalized()?;
            let n2 = self.s2.0.normal_at(s.u2, s.v2).normalized()?;
            Some(n1.cross(&n2)).filter(|c| c.length() < NEAR_TANGENT)
        };
        let travel = sample.point - prev.point;
        let along = |s: &MarchSample| across(s).map(|c| c.dot(&travel));
        matches!((along(prev), along(sample)), (Some(a), Some(b)) if a * b < 0.0)
    }

    /// The crossing `ahead` finds, its sample and zone.
    fn crossing_ahead(
        &self,
        sample: &MarchSample,
        travel: Vec3,
        step: f64,
    ) -> Option<(MarchSample, f64)> {
        match self.ahead(sample, travel, step)? {
            Ahead::Crossing(at, zone) => Some((at, zone)),
            Ahead::Touch(..) => None,
        }
    }

    /// What a march at `sample`, travelling along `travel` (unit) with
    /// steps of `step`, has come to: the crossing it is about to reach
    /// (within four steps or two zones ahead), or the touch whose zone it
    /// stands in. `None` when the surfaces are not near tangent there or
    /// neither is near; a contact found farther on sets the way to go
    /// before the next search.
    fn ahead(&self, sample: &MarchSample, travel: Vec3, step: f64) -> Option<Ahead> {
        let scales = (64.0 * step, NEAR_TANGENT);
        let contact = contact_near(self.s1, self.s2, sample, scales, self.tolerance)?;
        let ahead = contact.point - sample.point;
        let away = ahead.length();
        let Some((zone, _)) = crossing_of(&contact, self.tolerance) else {
            // A definite touch: halfway there before another look. A contact
            // read otherwise, undecided or within the tolerance all round,
            // says nothing of a crossing nearer (waited for, a cylinder and
            // a domed block a thousand across lost the tangent crossing
            // they meet in, and the result was served touching itself).
            if let SurfaceContactKind::TangentPoint { .. } = contact.classification.kind {
                if let Some(zone) = touch_zone(&contact, self.tolerance)
                    && away <= zone
                {
                    return Some(Ahead::Touch(contact.point, zone));
                }
                self.wait.set(0.5 * away);
            }
            return None;
        };
        let reach = (4.0 * step).max(2.0 * zone);
        if ahead.dot(&travel) < -10.0 * self.tolerance.linear() {
            self.wait.set(0.5 * away);
            return None;
        }
        if away > reach {
            self.wait.set(away - reach);
            return None;
        }
        Some(Ahead::Crossing(sample_at(&contact), zone))
    }

    /// Whether a march stepping from `prev` to `sample` may be nearing a
    /// crossing: the normals near tangent at `sample`, their sine falling,
    /// and its linear extrapolation reaching zero within four times the
    /// reach `crossing_ahead` accepts (the zone estimated from the sine's
    /// slope, the relative curvature along the step).
    fn approaching(&self, prev: &MarchSample, sample: &MarchSample, step: f64) -> bool {
        let (Some(now), Some(before)) = (
            normals_sine(self.s1.0, self.s2.0, sample),
            normals_sine(self.s1.0, self.s2.0, prev),
        ) else {
            return false;
        };
        let ds = sample.point.distance_to(&prev.point);
        let falling = before - now;
        if now >= NEAR_TANGENT || falling <= 0.0 || ds <= 0.0 {
            return false;
        }
        let slope = falling / ds;
        let zone = (2.0 * self.tolerance.linear() / slope).sqrt();
        now / slope <= 4.0 * (4.0 * step).max(2.0 * zone)
    }

    /// When Newton gives out (`samples`' last sample, travelling along
    /// `fallback` with steps of `step`) at a crossing: its sample pushed,
    /// `true`, and the trace ends there. Marches of a cone and a frustum
    /// crossing at their tangency all ended `newton-exhausted` at it.
    pub(super) fn rescue(&self, samples: &mut Vec<MarchSample>, fallback: Vec3, step: f64) -> bool {
        let Some(last) = samples.last().cloned() else {
            return false;
        };
        let travel = match samples.len() {
            n if n >= 2 => (last.point - samples[n - 2].point).normalized(),
            _ => None,
        }
        .unwrap_or(fallback);
        let Some((at, zone)) = self.crossing_ahead(&last, travel, step) else {
            return false;
        };
        if at.point.distance_to(&last.point) > self.tolerance.linear() {
            drop_overshoot(samples, &at);
            self.arrive(samples, at, zone, step);
        } else {
            samples.pop();
            self.arrive(samples, at, zone, step);
        }
        true
    }
}

impl Crossing<'_> {
    /// When a loop closes (`samples`' last back at its start) beside a
    /// crossing: the trace ends at the crossing, `true`. The start was a
    /// departure beside it, so the closing stretch has already run
    /// through the crossing toward the start: the samples within reach of
    /// it are dropped (the march back from the departure covers that
    /// stretch) and the trace approaches the crossing from the last
    /// sample outside. Searched whatever the normals' sine, once per
    /// closing trace: arriving along the fourth arm, the march closed on
    /// its start's ball 4.8e-5 past the crossing where the sine was
    /// 0.055, past the per-step gate, and its record dangled (scene
    /// 1055; 1060 within the gate).
    pub(super) fn closes_at_crossing(&self, samples: &mut Vec<MarchSample>, step: f64) -> bool {
        let Some(last) = samples.last().cloned() else {
            return false;
        };
        let Some((contact, zone, _)) =
            crossing_near(self.s1, self.s2, &last, (64.0 * step, 1.0), self.tolerance)
        else {
            return false;
        };
        let reach = (4.0 * step).max(2.0 * zone);
        if contact.point.distance_to(&last.point) > reach {
            return false;
        }
        let outside = samples
            .iter()
            .rposition(|s| s.point.distance_to(&contact.point) > reach);
        let Some(keep) = outside.filter(|k| *k > 0) else {
            return false;
        };
        samples.truncate(keep + 1);
        let at = sample_at(&contact);
        self.arrive(samples, at, zone, step);
        true
    }

    /// Ends the trace at the crossing `at` (its zone `zone`), at a pole on
    /// the meridian it came along: given the contact's own, the arms of a
    /// crossing at a ball's pole all left it one way (BB-V 15045).
    fn arrive(&self, samples: &mut Vec<MarchSample>, at: MarchSample, zone: f64, step: f64) {
        let before = samples.len();
        self.approach(samples, &at, zone, step);
        // Stations are solved from the last sample's parameters, over a seam
        // onto the next copy of the chart: left there, the jump back at the
        // crossing reads as a seam and the trace loses its end.
        let surfaces = (self.s1.0, self.s2.0);
        let periods = march_periods(surfaces.0, surfaces.1);
        let linear = self.tolerance.linear();
        for station in &mut samples[before..] {
            let windows = [self.s1.1, self.s2.1];
            *station = on_windows(
                surfaces,
                windows,
                periods,
                station.clone(),
                (Holds::Crossing, linear),
            );
        }
        let end = match samples.last() {
            Some(last) => {
                let uv1 = reached_from(self.s1.0, (at.u1, at.v1), (last.u1, last.v1));
                let uv2 = reached_from(self.s2.0, (at.u2, at.v2), (last.u2, last.v2));
                MarchSample {
                    u1: uv1.0,
                    v1: uv1.1,
                    u2: uv2.0,
                    v2: uv2.1,
                    ..at
                }
            }
            None => at,
        };
        samples.push(end);
    }

    /// Samples on the intersection from `samples`' last to the crossing
    /// `at` (its zone `zone`), one march step apart: the crossing is
    /// accepted up to four steps ahead, and pushed straight after the
    /// last sample its record ran the chord between, off both surfaces
    /// (a cylinder and a frustum crossing at their touch, the branch
    /// arriving 0.24 short of it: the record strayed 0.16 off both, its
    /// end dangled in the walk). Each station is projected onto the
    /// intersection until it is [`STRAIGHT_IN`] zones off; from the last of
    /// them the way is straight, projected onto the first surface and kept
    /// where it lies on the second within the tolerance. A station that fails
    /// is skipped.
    ///
    /// Where the surfaces stand a gap apart at the crossing the branches pass
    /// it by, bending away from its arms the nearer they come: the way in has
    /// to leave them. Straight from a point of a branch the gap goes from
    /// nothing to the crossing's own. Followed on to the zone and set on an
    /// older chord there, an arm jumped 14e-6 aside, over the seam it ran
    /// beside, back, and over it again (corpus BG-V 17776).
    pub(super) fn approach(
        &self,
        samples: &mut Vec<MarchSample>,
        at: &MarchSample,
        zone: f64,
        step: f64,
    ) {
        let Some(start) = samples.last().cloned() else {
            return;
        };
        let (s1, s2) = (self.s1.0, self.s2.0);
        let mut prev = start;
        for along in [true, false] {
            let from = prev.point;
            let chord = at.point - from;
            let Some(dir) = chord.normalized() else {
                return;
            };
            let stations = (chord.length() / step.max(self.tolerance.linear())).ceil() as usize;
            for k in 1..stations.min(MAX_APPROACH) {
                let target = from + chord * (k as f64 / stations as f64);
                if along && target.distance_to(&at.point) <= STRAIGHT_IN * zone {
                    break;
                }
                let on_both = along
                    .then(|| project_pair(s1, s2, &prev, &target, &dir, self.tolerance))
                    .flatten();
                let station =
                    on_both.or_else(|| project_first(s1, s2, &prev, &target, self.tolerance));
                let nearer = |q: &MarchSample| {
                    q.point.distance_to(&at.point) < prev.point.distance_to(&at.point)
                };
                if let Some(q) = station.filter(nearer) {
                    samples.push(q.clone());
                    prev = q;
                }
            }
        }
    }
}

/// The zones off a crossing its arms come straight in from.
const STRAIGHT_IN: f64 = 2.0;

/// Drops `samples`' last where it stepped past the crossing `at` its trace
/// ends in: the crossing pushed after it lay behind, and the record ran past
/// its own end and back by up to 1.5e-5. A ball's face took the spur for its
/// boundary, crossed itself there and could not be meshed (ST-V 12601).
fn drop_overshoot(samples: &mut Vec<MarchSample>, at: &MarchSample) {
    if let [.., prev, last] = samples.as_slice()
        && (last.point - prev.point).dot(&(at.point - last.point)) < 0.0
    {
        samples.pop();
    }
}

/// Most stations an approach to a crossing places.
const MAX_APPROACH: usize = 256;

/// `target` projected onto the intersection from `prev`'s parameters, and
/// settled on it: where the surfaces cross at a shallow angle the chord to the
/// crossing lies within the tolerance of both, and left on it an arm was cut
/// across its own bend, 1.2e-4 beside where it runs. The arm's seed was then
/// on no curve yet and it was followed twice (corpus SW-V 6477, SR-V 14331).
fn project_pair(
    s1: &SurfaceGeometry,
    s2: &SurfaceGeometry,
    prev: &MarchSample,
    target: &crate::geometry::Point3,
    dir: &Vec3,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    let uv1 = project_point_to_uv_near(s1, target, prev.u1, prev.v1)?;
    let uv2 = project_point_to_uv_near(s2, target, prev.u2, prev.v2)?;
    let (q, _) =
        march_project_with_iters(s1, uv1.0, uv1.1, s2, uv2.0, uv2.1, target, dir, tolerance)?;
    let q = settled((s1, s2), q, dir, tolerance.linear());
    // A projection that ran off along the other branch is no station.
    (q.point.distance_to(target) <= target.distance_to(&prev.point)).then_some(q)
}

/// `target` projected onto the first surface, kept where it lies on the
/// second within the tolerance.
fn project_first(
    s1: &SurfaceGeometry,
    s2: &SurfaceGeometry,
    prev: &MarchSample,
    target: &crate::geometry::Point3,
    tolerance: &Tolerance,
) -> Option<MarchSample> {
    let (u1, v1) = project_point_to_uv_near(s1, target, prev.u1, prev.v1)?;
    let point = s1.point_at(u1, v1);
    let (u2, v2) = project_point_to_uv_near(s2, &point, prev.u2, prev.v2)?;
    tolerance
        .within_linear(s2.point_at(u2, v2).distance_to(&point))
        .then_some(MarchSample {
            u1,
            v1,
            u2,
            v2,
            point,
        })
}

#[cfg(test)]
#[path = "marching_crossing_tests.rs"]
mod tests;
