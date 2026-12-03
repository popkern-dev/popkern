//! Where intersection records meet one another on a face: the face
//! curve arrangement's vertices (PK-1127).
//!
//! Every record lies on one face of each operand. Two records on one
//! face can cross or touch inside both: Villarceau's two circles cross
//! twice on the cutting plane, the six circles a cube cuts from its
//! midsphere touch at the edge midpoints, Viviani's figure eight
//! crosses itself. Such a meeting is a vertex of the result, yet no
//! record end and no edge-face hit lies there, so no candidate did,
//! and the records ran through it unsplit (measured: the complex
//! reported one edge's radial order changing between two stations).
//!
//! This stage finds them before the vertex table resolves identity:
//! each meeting becomes a candidate with an interior incidence on both
//! records (two on one record that meets itself), which resolution
//! decides with every other candidate and turns into paves. A meeting
//! is computed once per pair of records, so its identity is shared by
//! construction.
//!
//! **Finding them.** For records `C₁`, `C₂` the meetings are minima of
//! `d(s) = dist(C₁(s), C₂)` at most the tolerance. Searching over one
//! parameter, not two, keeps a tangential touch well posed: there the
//! two-parameter distance is stationary to fourth order along the
//! common tangent, while `d(s)` has an ordinary quadratic minimum. Each
//! sampled local minimum of the distance between the two curves'
//! polylines is refined by golden section on `d`.
//!
//! **Their extent.** A crossing at angle θ lies within the radius `r`
//! of both curves over `r / sin θ` along them, a touch with relative
//! curvature κ over about `√(2r / κ)`: either way the zone is measured,
//! the stretch of `C₁` within `r` of `C₂`, and carried by the candidate
//! so resolution clusters by it (two computations of one touch land
//! anywhere in that stretch).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval, closest_point_in_window};
use popkern_core::geometry::nurbs_curve::NurbsCurve;

use crate::intersect::IntersectionRecord;

/// Polyline stations per record.
pub(super) const SAMPLES: usize = 128;
/// Golden-section iterations per refinement.
pub(super) const REFINE_STEPS: usize = 60;
/// A meeting whose zone covers more than this fraction of the shorter
/// curve is an overlap of the two, not a meeting.
pub(super) const OVERLAP_FRACTION: f64 = 0.05;
/// Stations of the other record per pruning group.
const GROUP: usize = 8;
/// Records leaving a shared end at more than this sine of an angle
/// (about 6 degrees) cannot meet again within a station of it.
const END_ANGLE_SIN: f64 = 0.1;

/// Two records meeting inside at least one of them.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RecordMeeting {
    /// The records (equal for a record meeting itself).
    pub records: [usize; 2],
    /// The parameter of the meeting on each.
    pub params: [f64; 2],
    /// Where they meet: the midpoint of their two points.
    pub point: Point3,
    /// The distance between the two points.
    pub gap: f64,
    /// The stretch of the first record within the radius of the second
    /// about the meeting (its larger side).
    pub zone: f64,
    /// Sine of the angle between the curves there.
    pub sin_angle: f64,
}

/// The faces record `k` lies on, as `(body, face bits)`, its bodies
/// `pair`.
fn faces_of(r: &IntersectionRecord, [i, j]: [usize; 2]) -> [(usize, u64); 2] {
    use slotmap::Key;
    [(i, r.face_a.data().as_ffi()), (j, r.face_b.data().as_ffi())]
}

/// Every meeting of a two-operand boolean's `records` (all between
/// operands 0 and 1) that share a face (`record_meetings_over`).
#[cfg(test)]
pub(crate) fn record_meetings(records: &[IntersectionRecord], radius: f64) -> Vec<RecordMeeting> {
    record_meetings_over(records, |_| [0, 1], radius)
}

/// Every meeting of `records` that share a face of one body, within
/// `radius`, that lies inside at least one of the two (meetings at both
/// records' ends are their end candidates already); record `k` lies
/// between the bodies `pair(k)`, so records of different body pairs on
/// a face of one body meet as one pair's do (W4).
pub(crate) fn record_meetings_over(
    records: &[IntersectionRecord],
    pair: impl Fn(usize) -> [usize; 2],
    radius: f64,
) -> Vec<RecordMeeting> {
    // Sampled only for a pair the closed form leaves (PK-1161).
    let samples: Vec<std::cell::OnceCell<Vec<(f64, Point3)>>> =
        records.iter().map(|_| std::cell::OnceCell::new()).collect();
    let sampled = |k: usize| {
        samples[k].get_or_init(|| super::meetings_sample::sample(&records[k].curve.curve_3d))
    };
    let mut out = Vec::new();
    // A trim residue meets no record of its own pair (its walk owns
    // it), but another pair's record crossing it on a face of one body
    // is a vertex of both (a residue of (A, B) crossing a record of
    // (B, C) on a face of B, as the partition's crossing split found).
    let residue = |k: usize| records[k].residue_owner_a.is_some();
    for i in 0..records.len() {
        for j in i..records.len() {
            if (residue(i) || residue(j)) && pair(i) == pair(j) {
                continue;
            }
            let shares = faces_of(&records[i], pair(i))
                .iter()
                .any(|f| faces_of(&records[j], pair(j)).contains(f));
            if !shares {
                continue;
            }
            let (ci, cj): (&NurbsCurve, &NurbsCurve) =
                (&records[i].curve.curve_3d, &records[j].curve.curve_3d);
            // A segment never meets itself.
            if i == j && super::meetings_line::straight(ci).is_some() {
                continue;
            }
            let found = match (i != j)
                .then(|| super::meetings_line::line_meeting(ci, cj, radius))
                .flatten()
            {
                Some(line) => line.into_iter().collect(),
                None if i != j
                    && !super::meetings_sample::boxes_meet(sampled(i), sampled(j), radius) =>
                {
                    Vec::new()
                }
                None if i != j => {
                    // A curve whose stations are farther apart than the
                    // other curve is long is sampled again near it: a
                    // ball's equator (chord 0.3) never saw the lens of
                    // two balls 2e-6 deep (2.4e-3 across) it crosses.
                    let pi = super::meetings_sample::near_other(ci, sampled(i), sampled(j), radius);
                    let pj = super::meetings_sample::near_other(cj, sampled(j), sampled(i), radius);
                    meetings_between(ci, &pi, cj, &pj, false, radius)
                }
                None => meetings_between(ci, sampled(i), cj, sampled(j), true, radius),
            };
            for m in found {
                let (si, sj, gap, zone, sin_angle) = m;
                // At an end along the curve, not merely where its end is:
                // a closed record's end lies on it, and a crossing there
                // with another branch of the same record is interior to
                // that branch.
                let at_end = |c: &NurbsCurve, s: f64| {
                    let (a, b) = c.parameter_range();
                    [a, b].iter().any(|&e| {
                        super::meetings_line::length_between(c, e.min(s), e.max(s))
                            <= zone.max(radius) + radius
                    })
                };
                if at_end(ci, si) && at_end(cj, sj) {
                    continue;
                }
                let (pi, pj) = (ci.point_at(si), cj.point_at(sj));
                out.push(RecordMeeting {
                    records: [i, j],
                    params: [si, sj],
                    point: Point3::new(
                        0.5 * (pi.x + pj.x),
                        0.5 * (pi.y + pj.y),
                        0.5 * (pi.z + pj.z),
                    ),
                    gap,
                    zone,
                    sin_angle,
                });
            }
        }
    }
    out
}

/// The passes of `ci` over `ri` and `cj` over `rj` within `radius`, as
/// `(si, sj, gap)`: each a minimum of the distance from `ci` to `cj`,
/// placed where they run parallel in its stretch within the radius
/// (`pass_place`), the search `record_meetings` makes (PK-1183: the
/// partition's crossing search took only the curve intersector's hits,
/// under the bare tolerance, and two rims passing 1.0000006e-6 apart,
/// within the reach, met nowhere).
pub(crate) fn passes_between(
    (ci, ri): (&dyn CurveEval, (f64, f64)),
    (cj, rj): (&dyn CurveEval, (f64, f64)),
    radius: f64,
) -> Vec<(f64, f64, f64)> {
    let (pi, pj) = (
        super::meetings_sample::sample_between(ci, ri.0, ri.1),
        super::meetings_sample::sample_between(cj, rj.0, rj.1),
    );
    if !super::meetings_sample::boxes_meet(&pi, &pj, radius) {
        return Vec::new();
    }
    meetings_between(ci, &pi, cj, &pj, false, radius)
        .into_iter()
        .map(|(si, sj, gap, _, _)| (si, sj, gap))
        .collect()
}

/// The stations of a closed curve `pc` on the far side of its closure
/// from station `m`, when `m` lies within the refinement's two stations
/// of either end, as `(w0, w1, seed)`: a closed record's first and last
/// stations are one point, so the station nearest a point beside the
/// closure may be taken at either end while the foot lies across it (a
/// closure moved beside a triple point, the crossing at s = 0.997 and
/// the nearest station s = 0; refined over s in [0, 0.016] alone, the
/// three rods' meeting there was lost). `None` for an open curve or a
/// station away from the ends.
fn wrapped_window(pc: &[(f64, Point3)], m: usize, radius: f64) -> Option<(f64, f64, f64)> {
    let last = pc.len().checked_sub(1)?;
    if last < 4 || pc[0].1.distance_to(&pc[last].1) > radius {
        return None;
    }
    if m <= 2 {
        Some((pc[last - 2].0, pc[last].0, pc[last].0))
    } else if m >= last - 2 {
        Some((pc[0].0, pc[2].0, pc[0].0))
    } else {
        None
    }
}

/// Meetings of `ci` with `cj` (with itself when `same`): sampled local
/// minima of the stations' distance to the other polyline, refined.
/// Each is `(s on ci, s on cj, gap, zone, sin angle)`.
fn meetings_between(
    ci: &dyn CurveEval,
    pi: &[(f64, Point3)],
    cj: &dyn CurveEval,
    pj: &[(f64, Point3)],
    same: bool,
    radius: f64,
) -> Vec<(f64, f64, f64, f64, f64)> {
    let chord_of = |pts: &[(f64, Point3)]| {
        pts.windows(2)
            .map(|w| w[0].1.distance_to(&w[1].1))
            .fold(0.0_f64, f64::max)
    };
    let chord = chord_of(pi).max(chord_of(pj));
    // A record meets itself only away from its own neighbourhood: more
    // than a tenth of its parameter range apart, and not across its
    // closing seam.
    let (a, b) = (pi[0].0, pi[pi.len() - 1].0);
    let far = |k: usize, m: usize| {
        if !same {
            return true;
        }
        let gap = k.abs_diff(m).min(SAMPLES - k.abs_diff(m).min(SAMPLES));
        gap > SAMPLES / 10
    };
    // Per station of ci, its nearest station of cj, among those within
    // `chord + radius` (only those can start a meeting): cj's stations
    // in groups whose boxes lie farther are never measured, and a
    // station with none near reads infinitely far, which decides the
    // local-minimum tests below as its true distance would (both lie
    // past the bound every candidate is within).
    let reach = chord + radius;
    let groups: Vec<(usize, usize, [f64; 3], [f64; 3])> = (0..pj.len())
        .step_by(GROUP)
        .map(|g0| {
            let g1 = (g0 + GROUP).min(pj.len());
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for (_, q) in &pj[g0..g1] {
                for (k, v) in [q.x, q.y, q.z].into_iter().enumerate() {
                    lo[k] = lo[k].min(v);
                    hi[k] = hi[k].max(v);
                }
            }
            (g0, g1, lo, hi)
        })
        .collect();
    let nearest: Vec<(usize, f64)> = pi
        .iter()
        .enumerate()
        .map(|(k, (_, p))| {
            let mut best = (0, f64::INFINITY);
            for &(g0, g1, lo, hi) in &groups {
                let gap = [p.x, p.y, p.z]
                    .into_iter()
                    .enumerate()
                    .map(|(a, v)| (lo[a] - v).max(v - hi[a]).max(0.0))
                    .fold(0.0_f64, |acc, x| acc + x * x)
                    .sqrt();
                if gap > reach {
                    continue;
                }
                for (m, (_, q)) in pj.iter().enumerate().take(g1).skip(g0) {
                    if !far(k, m) {
                        continue;
                    }
                    let d = p.distance_to(q);
                    if d < best.1 {
                        best = (m, d);
                    }
                }
            }
            best
        })
        .collect();
    let mut out: Vec<(f64, f64, f64, f64, f64)> = Vec::new();
    for k in 0..pi.len() {
        let d = nearest[k].1;
        if d > chord + radius {
            continue;
        }
        let before = if k > 0 {
            nearest[k - 1].1
        } else {
            f64::INFINITY
        };
        let after = nearest.get(k + 1).map_or(f64::INFINITY, |n| n.1);
        if d > before || d > after {
            continue;
        }
        let m = nearest[k].0;
        // Two records leaving one shared end at an angle meet there
        // and nowhere else within a station of it: their end meeting is
        // dropped below (at an end of both), so it is not refined
        // (records of a box meet so at every corner; refining each cost
        // a box union most of its time).
        let last = |pts: &[(f64, Point3)]| pts.len() - 1;
        if !same && (k == 0 || k == last(pi)) && (m == 0 || m == last(pj)) && d <= radius {
            let (ti, tj) = (ci.tangent_at(pi[k].0), cj.tangent_at(pj[m].0));
            let sin = ti.cross(&tj).length() / (ti.length() * tj.length()).max(1e-300);
            if sin > END_ANGLE_SIN {
                continue;
            }
        }
        let lo = pi[k.saturating_sub(1)].0;
        let hi = pi[(k + 1).min(pi.len() - 1)].0;
        let (wj0, wj1) = (pj[m.saturating_sub(2)].0, pj[(m + 2).min(pj.len() - 1)].0);
        let seed = std::cell::Cell::new(pj[m].0);
        let wrapped = wrapped_window(pj, m, radius);
        let wrapped_seed = std::cell::Cell::new(wrapped.map_or(0.0, |w| w.2));
        let dist = |s: f64| {
            let p = ci.point_at(s);
            let t = super::meetings_foot::warm_foot(cj, &p, (wj0, wj1), &seed);
            let near = (p.distance_to(&cj.point_at(t)), t);
            let Some((w0, w1, _)) = wrapped else {
                return near;
            };
            let u = super::meetings_foot::warm_foot(cj, &p, (w0, w1), &wrapped_seed);
            let across = (p.distance_to(&cj.point_at(u)), u);
            if across.0 < near.0 { across } else { near }
        };
        // Every pass in the bracket: two shallow crossings a station
        // apart are one sampled minimum.
        let dist0 = |s: f64| dist(s).0;
        for s in super::meetings_foot::bracket_minima((lo, hi), &dist0, radius, 3) {
            let (gap, t) = dist(s);
            // A record meeting itself is found from both of its sides: keep
            // the one with the first parameter lower.
            if gap > radius || (same && s > t) {
                continue;
            }
            let other = (cj, (pj[0].0, pj[pj.len() - 1].0));
            let Some(s) = super::meetings_foot::pass_place(ci, other, s, (a, b), dist, radius)
            else {
                continue;
            };
            let (gap, t) = dist(s);
            let zone = super::meetings_foot::zone_along(ci, s, (a, b), |x| dist(x).0, radius);
            // A stretch where the curves coincide (a record lying along a
            // boundary edge, cubes sharing an edge) is an overlap, a common
            // block of the two, not a vertex: every sampled minimum on it
            // would otherwise split the edge (measured: two cubes touching
            // along an edge grew from 16 to 92 vertices). Probed against
            // the whole of the other curve, a twentieth of this one's range
            // either side: a touch has left the radius long before.
            if !same {
                let (c0, c1) = (pj[0].0, pj[pj.len() - 1].0);
                let step = OVERLAP_FRACTION * (b - a);
                let still_on = |x: f64| {
                    let x = x.clamp(a.min(b), a.max(b));
                    let p = ci.point_at(x);
                    p.distance_to(&cj.point_at(closest_point_in_window(cj, &p, c0, c1))) <= radius
                };
                if still_on(s - step) && still_on(s + step) {
                    continue;
                }
            }
            // One meeting found from neighbouring stations (inside a touch's
            // flat stretch the refinement lands anywhere): one is kept.
            let here = ci.point_at(s);
            if out
                .iter()
                .any(|o| ci.point_at(o.0).distance_to(&here) <= o.3.max(zone) + radius)
            {
                continue;
            }
            let (ti, tj) = (ci.tangent_at(s), cj.tangent_at(t));
            let sin_angle = ti.cross(&tj).length() / (ti.length() * tj.length()).max(1e-300);
            out.push((s, t, gap, zone, sin_angle));
        }
    }
    out
}

#[cfg(test)]
#[path = "meetings_tests.rs"]
mod tests;
