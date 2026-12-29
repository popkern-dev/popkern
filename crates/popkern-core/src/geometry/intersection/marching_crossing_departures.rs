//! The branches leaving a tangent crossing: where a trace ends at one, each
//! branch half is seeded for a trace of its own (see `marching_crossing`).

use super::MarchSample;
use super::marching_crossing::{Crossing, Window};
use super::marching_crossing_contact::{NEAR_TANGENT, crossing_near, sample_at};
use super::marching_newton::march_project_with_iters;
use super::marching_span::velocity_on;
use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv_near;
use crate::tolerance::Tolerance;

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
    let extent = reach_of(samples);
    [&samples[0], &samples[samples.len() - 1]]
        .into_iter()
        .flat_map(|end| crossing_departures(s1, s2, end, extent, tolerance))
        .collect()
}

/// An arm the windows cut before it left the zone of the crossing it ends at
/// (its `last` sample, or its first), laid anew from its cut end. In the zone
/// the arm runs where the surfaces lie nearest the touch, not where they
/// meet, up to the tolerance apart; its cut end is solved, on both. The last
/// step ran 1.3e-6 across from the one to the other, and the curve through
/// them hooked 4e-8 off its face (corpus PW-V 10454).
pub(crate) fn cut_within_zone(
    mut samples: Vec<MarchSample>,
    last: bool,
    s1: (&SurfaceGeometry, Window),
    s2: (&SurfaceGeometry, Window),
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    const STATIONS: f64 = 8.0;
    if !last {
        samples.reverse();
    }
    let laid = || {
        let [cut, .., at] = samples.as_slice() else {
            return None;
        };
        let near = crossing_near(s1, s2, at, (reach_of(&samples), NEAR_TANGENT), tolerance);
        let (_, zone, _) = near?;
        if samples
            .iter()
            .any(|s| s.point.distance_to(&at.point) > zone)
        {
            return None;
        }
        let mut laid = vec![cut.clone()];
        let crossing = Crossing::new(s1, s2, tolerance);
        crossing.approach(
            &mut laid,
            at,
            zone,
            cut.point.distance_to(&at.point) / STATIONS,
        );
        laid.push(at.clone());
        Some(laid)
    };
    let mut samples = laid().unwrap_or(samples);
    if !last {
        samples.reverse();
    }
    samples
}

/// How far from an end of `samples`, a trace, its crossing's contact is
/// looked for: sixteen of its mean steps.
fn reach_of(samples: &[MarchSample]) -> f64 {
    let arc: f64 = samples
        .windows(2)
        .map(|w| w[0].point.distance_to(&w[1].point))
        .sum();
    16.0 * arc / (samples.len() - 1) as f64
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
    let halves: Vec<Vec3> = branches.iter().flat_map(|b| [*b, *b * -1.0]).collect();
    for b in &halves {
        let target = at.point + *b * out;
        let projected = || {
            let uv1 = project_point_to_uv_near(s1.0, &target, at.u1, at.v1)?;
            Some((uv1, project_point_to_uv_near(s2.0, &target, at.u2, at.v2)?))
        };
        // Beside the edge of a free-form chart the projection stops at the
        // edge, and from there the solve slid onto the next half: two starts
        // for one of them, none for the other (corpus PW-V 10437). The
        // charts run on past their edges as the surfaces head at the
        // crossing.
        let run_on = || {
            let on = |s: &SurfaceGeometry, uv: (f64, f64)| {
                let (du, dv) = velocity_on(s, s.first_partials(uv.0, uv.1), b)?;
                Some((uv.0 + du * out, uv.1 + dv * out))
            };
            Some((on(s1.0, (at.u1, at.v1))?, on(s2.0, (at.u2, at.v2))?))
        };
        let solved = |(uv1, uv2): ((f64, f64), (f64, f64))| {
            march_project_with_iters(
                s1.0, uv1.0, uv1.1, s2.0, uv2.0, uv2.1, &target, b, tolerance,
            )
            .map(|(seed, _)| seed)
        };
        // On the branch half, past the zone, and on no other half.
        let own = |seed: &MarchSample| {
            let away = seed.point - at.point;
            away.dot(b) >= zone && halves.iter().all(|c| away.dot(c) <= away.dot(b))
        };
        let from = |start: Option<_>| start.and_then(solved).filter(own);
        seeds.extend(from(projected()).or_else(|| from(run_on())));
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
