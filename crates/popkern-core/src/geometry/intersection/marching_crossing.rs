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

use super::MarchSample;
use super::marching_newton::march_project_with_iters;
use crate::geometry::Vec3;
use crate::geometry::intersection::contact_classify::{ContactScale, SurfaceContactKind};
use crate::geometry::intersection::contact_discovery::{SurfaceContact, contact_from};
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

/// A parameter window.
type Window = ((f64, f64), (f64, f64));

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
    /// ahead, the sample at it: `true` then, and the trace ends there.
    /// The crossing is searched only where the normals' sine falls
    /// toward zero within reach (`approaching`): the search is a Newton
    /// over closest points, and run at every near-tangent step it held
    /// a ball and a NURBS sheet past ten minutes.
    pub(super) fn push(
        &self,
        samples: &mut Vec<MarchSample>,
        sample: MarchSample,
        fallback: Vec3,
        step: f64,
    ) -> bool {
        let at = match samples.last() {
            Some(prev) if self.waited(prev, &sample) && self.approaching(prev, &sample, step) => {
                let travel = (sample.point - prev.point).normalized().unwrap_or(fallback);
                self.crossing_ahead(&sample, travel, step)
            }
            _ => None,
        };
        samples.push(sample);
        match at {
            Some((at, zone)) => {
                drop_overshoot(samples, &at);
                self.approach(samples, &at, zone, step);
                samples.push(at);
                true
            }
            None => false,
        }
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

    /// The crossing a march at `sample`, travelling along `travel` (unit)
    /// with steps of `step`, is about to reach (within four steps or two
    /// zones ahead): the sample at it. `None` when the surfaces are not near
    /// tangent there or no crossing lies ahead; a contact found farther on
    /// sets the way to go before the next search.
    fn crossing_ahead(
        &self,
        sample: &MarchSample,
        travel: Vec3,
        step: f64,
    ) -> Option<(MarchSample, f64)> {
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
        Some((sample_at(&contact), zone))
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
            self.approach(samples, &at, zone, step);
            samples.push(at);
        } else if let Some(end) = samples.last_mut() {
            *end = at;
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
        self.approach(samples, &at, zone, step);
        samples.push(at);
        true
    }

    /// Samples on the intersection from `samples`' last to the crossing
    /// `at` (its zone `zone`), one march step apart: the crossing is
    /// accepted up to four steps ahead, and pushed straight after the
    /// last sample its record ran the chord between, off both surfaces
    /// (a cylinder and a frustum crossing at their touch, the branch
    /// arriving 0.24 short of it: the record strayed 0.16 off both, its
    /// end dangled in the walk). Outside the zone each station is
    /// projected onto the intersection; inside it, where the surfaces lie
    /// within the tolerance of each other and the intersection's
    /// projection is singular, onto the first surface, kept where it lies
    /// on the second within the tolerance. A station that fails is
    /// skipped.
    fn approach(&self, samples: &mut Vec<MarchSample>, at: &MarchSample, zone: f64, step: f64) {
        let Some(start) = samples.last().cloned() else {
            return;
        };
        let chord = at.point - start.point;
        let length = chord.length();
        let Some(dir) = chord.normalized() else {
            return;
        };
        let stations = (length / step.max(self.tolerance.linear())).ceil() as usize;
        let (s1, s2) = (self.s1.0, self.s2.0);
        let mut prev = start.clone();
        for k in 1..stations.min(MAX_APPROACH) {
            let target = start.point + chord * (k as f64 / stations as f64);
            let station = if target.distance_to(&at.point) > zone {
                project_pair(s1, s2, &prev, &target, &dir, self.tolerance)
            } else {
                None
            }
            .or_else(|| project_first(s1, s2, &prev, &target, self.tolerance));
            if let Some(q) = station
                .filter(|q| q.point.distance_to(&at.point) < prev.point.distance_to(&at.point))
            {
                samples.push(q.clone());
                prev = q;
            }
        }
    }
}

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

/// `target` projected onto the intersection from `prev`'s parameters.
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

/// The normals' sine below which the march looks for a crossing ahead.
const NEAR_TANGENT: f64 = 0.05;

/// The sine between the surfaces' normals at `sample`.
fn normals_sine(s1: &SurfaceGeometry, s2: &SurfaceGeometry, sample: &MarchSample) -> Option<f64> {
    let n1 = s1.normal_at(sample.u1, sample.v1).normalized()?;
    let n2 = s2.normal_at(sample.u2, sample.v2).normalized()?;
    Some(n1.cross(&n2).length())
}

/// The crossing at or near `sample` (`h` the difference step): the
/// contact, its zone (where the surfaces lie within the tolerance) and
/// the branch directions. `None` where the surfaces are not near tangent
/// or meet in no crossing there.
fn crossing_near(
    (s1, w1): (&SurfaceGeometry, Window),
    (s2, w2): (&SurfaceGeometry, Window),
    sample: &MarchSample,
    (extent, near_tangent): (f64, f64),
    tolerance: &Tolerance,
) -> Option<(SurfaceContact, f64, Vec<Vec3>)> {
    let contact = contact_near(
        (s1, w1),
        (s2, w2),
        sample,
        (extent, near_tangent),
        tolerance,
    )?;
    let (zone, branches) = crossing_of(&contact, tolerance)?;
    Some((contact, zone, branches))
}

/// The contact at or near `sample`, of any kind.
fn contact_near(
    (s1, w1): (&SurfaceGeometry, Window),
    (s2, w2): (&SurfaceGeometry, Window),
    sample: &MarchSample,
    (extent, near_tangent): (f64, f64),
    tolerance: &Tolerance,
) -> Option<SurfaceContact> {
    if normals_sine(s1, s2, sample)? >= near_tangent {
        return None;
    }
    let width = |w: Window| (w.0.1 - w.0.0).abs().max((w.1.1 - w.1.0).abs());
    let scale = ContactScale {
        linear: tolerance.linear(),
        extent: extent.max(tolerance.linear()),
    };
    let h = 1e-6 * width(w1).max(1e-9);
    contact_from((s1, w1), (s2, w2), (sample.u1, sample.v1), h, scale)
}

/// The zone and branch directions of `contact` where it is a crossing.
fn crossing_of(contact: &SurfaceContact, tolerance: &Tolerance) -> Option<(f64, Vec<Vec3>)> {
    let SurfaceContactKind::CrossingPoint { branches } = &contact.classification.kind else {
        return None;
    };
    let branches: Vec<Vec3> = branches.iter().filter_map(|b| b.normalized()).collect();
    let lambda = contact
        .classification
        .eigenvalues
        .map(|[l0, l1]| l0.abs().min(l1.abs()))
        .filter(|l| *l > 0.0)?;
    let zone = (2.0 * tolerance.linear() / lambda).sqrt();
    Some((zone, branches))
}

/// The march sample at a contact.
fn sample_at(contact: &SurfaceContact) -> MarchSample {
    MarchSample {
        u1: contact.uv1.0,
        v1: contact.uv1.1,
        u2: contact.uv2.0,
        v2: contact.uv2.1,
        point: contact.point,
    }
}

/// Seeds on the branch halves leaving the crossings `samples` (a trace)
/// ends at (`crossing_departures`), its mean step scaling the contact
/// search.
pub(crate) fn departures_at_ends(
    samples: &[MarchSample],
    s1: (&SurfaceGeometry, Window),
    s2: (&SurfaceGeometry, Window),
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    if samples.len() < 2 {
        return Vec::new();
    }
    let arc: f64 = samples
        .windows(2)
        .map(|w| w[0].point.distance_to(&w[1].point))
        .sum();
    let extent = 64.0 * arc / (samples.len() - 1) as f64;
    [&samples[0], &samples[samples.len() - 1]]
        .into_iter()
        .flat_map(|end| crossing_departures(s1, s2, end, extent, tolerance))
        .collect()
}

/// Where a trace ending at `end` stands at a tangent crossing (within
/// the tolerance): a seed on each branch half leaving it, twice the zone
/// out, solved from parameters projected there (Newton from the
/// crossing's own parameters starts where the Jacobian is singular).
/// Empty when `end` is no crossing. `extent` scales the contact search.
fn crossing_departures(
    s1: (&SurfaceGeometry, Window),
    s2: (&SurfaceGeometry, Window),
    end: &MarchSample,
    extent: f64,
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    let Some((contact, zone, branches)) =
        crossing_near(s1, s2, end, (extent, NEAR_TANGENT), tolerance)
    else {
        return Vec::new();
    };
    if contact.point.distance_to(&end.point) > 10.0 * tolerance.linear() {
        return Vec::new();
    }
    let at = sample_at(&contact);
    let out = 2.0 * zone;
    let mut seeds = Vec::new();
    for b in branches.iter().flat_map(|b| [*b, *b * -1.0]) {
        let target = at.point + b * out;
        let (Some(uv1), Some(uv2)) = (
            project_point_to_uv_near(s1.0, &target, at.u1, at.v1),
            project_point_to_uv_near(s2.0, &target, at.u2, at.v2),
        ) else {
            continue;
        };
        let Some((seed, _)) = march_project_with_iters(
            s1.0, uv1.0, uv1.1, s2.0, uv2.0, uv2.1, &target, &b, tolerance,
        ) else {
            continue;
        };
        // On the branch half, past the zone.
        if (seed.point - at.point).dot(&b) >= zone {
            seeds.push(seed);
        }
    }
    // Halves bending away from their tangents within the zone, where the
    // tangent seed gave out, are read on a ring (`marching_crossing_ring`).
    if seeds.len() < 2 * branches.len()
        && let Some(first) = branches.first()
    {
        for seed in
            super::marching_crossing_ring::ring_departures(s1.0, s2.0, &at, *first, out, tolerance)
        {
            if seeds
                .iter()
                .all(|s| s.point.distance_to(&seed.point) > zone)
            {
                seeds.push(seed);
            }
        }
    }
    seeds
}

#[cfg(test)]
#[path = "marching_crossing_tests.rs"]
mod tests;
