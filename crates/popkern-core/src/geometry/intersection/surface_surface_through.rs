//! The curve a march returns: the cubics its spans were judged by, joined.
//!
//! A step is as long as the cubic laid over it holds to the surfaces' curve
//! (`marching_span`). A spline fitted to the samples afterwards is another
//! curve, which nothing had measured: on samples each on the curve and no
//! span off it by a tenth of the tolerance, fits stood 1e-4 off a surface
//! between two samples beside a chart's pole, and a record so far from a
//! ball's seam was never cut where the seam crossed it (SW-V 16154, a wrong
//! volume). So the spans themselves are returned, one cubic each, the
//! tangent continuous from one to the next, in space and in both charts by
//! one parameter: the length along the curve.

use crate::error::CoreError;
use crate::geometry::chart::{Axis, ChartDescriptor, ops::aligned};
use crate::geometry::curve_account::{CurveAccount, CurveEnd};
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::intersection::marching::march_periods;
use crate::geometry::intersection::marching::marching_rules::Holds;
use crate::geometry::intersection::marching::marching_settle::settled;
use crate::geometry::intersection::marching::marching_space::foot;
use crate::geometry::intersection::marching::marching_span::{
    Heading, Span, heading, lost_coordinate, rounding_off, velocity_on,
};
use crate::geometry::intersection::surface_surface::distinct_samples;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// The two surfaces a curve lies on.
type Surfaces<'a> = (&'a SurfaceGeometry, &'a SurfaceGeometry);

/// A span strays by no more of the tolerance than this, or is halved.
const MOST_OFF: f64 = 1.0 / 8.0;
/// Most halvings of one span. Each brings a cubic sixteen times nearer once
/// it is near at all: beside a pole the chart may turn about in a hundredth
/// of it.
const HALVINGS: usize = 20;
/// Most halvings in a row that bring it no nearer.
const VAIN: usize = 4;
/// A heading is the curve's where it runs along its samples to within
/// about half a radian. Beside a tangency it is the normals' rounding.
const ALONG_SAMPLES: f64 = 0.88;

/// The curve through `samples`, in order along the surfaces' intersection:
/// within `linear` of both surfaces between them too, wherever the surfaces
/// cross at an angle that says where it runs.
pub(crate) fn curve_through(
    surfaces: Surfaces<'_>,
    samples: &[MarchSample],
    (is_closed, ends): (bool, [CurveEnd; 2]),
    linear: f64,
) -> Result<CurveOnSurface, CoreError> {
    let given = distinct_samples(samples);
    if given.len() < 2 {
        return Err(CoreError::PreconditionFailed(
            "Degenerate curve (zero length)".into(),
        ));
    }
    let mut stations = headings(surfaces, given);
    ended(surfaces, &mut stations, linear);
    stations.reverse();
    ended(surfaces, &mut stations, linear);
    stations.reverse();
    let stations = held(surfaces, stations, linear);
    Ok(laid(
        surfaces,
        Holds::Crossing,
        &stations,
        (is_closed, ends),
    ))
}

/// The curve through `samples`, in order along a touch of the surfaces: each
/// step was judged by the cubic it is. Its charts run on past their seams.
pub(crate) fn curve_along_touch(
    surfaces: Surfaces<'_>,
    holds: Holds,
    samples: &[MarchSample],
    (is_closed, ends): (bool, [CurveEnd; 2]),
) -> Option<CurveOnSurface> {
    let mut given = distinct_samples(samples);
    if given.len() < 2 {
        return None;
    }
    let charts = [surfaces.0, surfaces.1].map(|s| ChartDescriptor::of(s, &Tolerance::default()));
    for k in 1..given.len() {
        let last = given[k - 1].clone();
        let s = &mut given[k];
        (s.u1, s.v1) = aligned(&charts[0], (s.u1, s.v1), (last.u1, last.v1));
        (s.u2, s.v2) = aligned(&charts[1], (s.u2, s.v2), (last.u2, last.v2));
    }
    let stations: Vec<Station> = (0..given.len())
        .map(|k| {
            let (from, to) = (k.saturating_sub(1), (k + 1).min(given.len() - 1));
            let way = given[to].point - given[from].point;
            let heading = holds.heading(surfaces, &given[k], (1.0, Some(&way)));
            (given[k].clone(), heading)
        })
        .collect();
    Some(laid(surfaces, holds, &stations, (is_closed, ends)))
}

/// The cubics between `stations`, joined.
fn laid(
    surfaces: Surfaces<'_>,
    holds: Holds,
    stations: &[Station],
    (is_closed, ends): (bool, [CurveEnd; 2]),
) -> CurveOnSurface {
    let mut at = vec![0.0];
    for pair in stations.windows(2) {
        let last = at[at.len() - 1];
        at.push(last + length(surfaces, holds, &pair[0], &pair[1]));
    }
    let point = |p: Point3| [p.x, p.y, p.z];
    let space: Vec<_> = stations
        .iter()
        .map(|(s, h)| (point(s.point), h.map(|h| [h.along.x, h.along.y, h.along.z])))
        .collect();
    let chart = |k: usize| -> Vec<_> {
        stations
            .iter()
            .map(|(s, h)| {
                let (u, v) = if k == 0 { (s.u1, s.v1) } else { (s.u2, s.v2) };
                let speed = h.and_then(|h| h.charts[k]);
                ([u, v, 0.0], speed.map(|(du, dv)| [du, dv, 0.0]))
            })
            .collect()
    };
    CurveOnSurface {
        curve_3d: joined(&at, &space),
        curve_uv1: joined(&at, &chart(0)),
        curve_uv2: joined(&at, &chart(1)),
        is_closed,
        account: CurveAccount::marched(ends),
    }
    .measured(surfaces)
}

/// A sample and the curve's heading there, where the surfaces give one.
type Station = (MarchSample, Option<Heading>);

/// Each sample with its heading, facing the way the samples run.
fn headings(surfaces: Surfaces<'_>, samples: Vec<MarchSample>) -> Vec<Station> {
    let facing: Vec<Option<Vec3>> = (0..samples.len())
        .map(|i| {
            let before = samples[i.saturating_sub(1)].point;
            let after = samples[(i + 1).min(samples.len() - 1)].point;
            (after - before).normalized()
        })
        .collect();
    samples
        .into_iter()
        .zip(facing)
        .map(|(sample, facing)| {
            let heading = facing.and_then(|f| {
                let one = heading(surfaces, &sample, 1.0)?;
                let sign = if one.along.dot(&f) < 0.0 { -1.0 } else { 1.0 };
                let found = heading(surfaces, &sample, sign)?;
                (found.along.dot(&f) >= ALONG_SAMPLES).then_some(found)
            });
            (sample, heading)
        })
        .collect()
}

/// The first station given a heading where the surfaces give none, or not
/// in both charts, at a chart's pole or a tangent crossing: the one a parabola from the station
/// after it arrives with. Stations are solved towards it, halfway each, until
/// the cubic so ended holds: the parabola's error goes with the length.
fn ended(surfaces: Surfaces<'_>, stations: &mut Vec<Station>, linear: f64) {
    let whole = |h: Heading| h.charts.iter().all(Option::is_some);
    if stations[0].1.is_some_and(whole) {
        return;
    }
    let (mut best, mut vain) = (f64::INFINITY, VAIN);
    for _ in 0..HALVINGS {
        let sample = arrived(surfaces, &stations[0].0, &stations[1]);
        let Some(at_end) = parabolic(surfaces, &sample, &stations[1]) else {
            return;
        };
        let end = (sample, Some(at_end));
        let Some((off, span)) = strays(surfaces, &end, &stations[1], linear) else {
            stations[0] = end;
            return;
        };
        vain = if off < 0.5 * best { VAIN } else { vain - 1 };
        best = best.min(off);
        let next = (vain > 0)
            .then(|| middle(surfaces, &span, linear))
            .flatten();
        let Some(next) = next else {
            stations[0] = end;
            return;
        };
        stations.insert(1, next);
    }
}

/// `end` with the coordinate a pole leaves open there read from the course
/// at `next`: any names the place, and another turned the curve about it.
fn arrived(surfaces: Surfaces<'_>, end: &MarchSample, next: &Station) -> MarchSample {
    let mut out = end.clone();
    let Some(facing) = next.1 else {
        return out;
    };
    let chord = next.0.point - end.point;
    let way = chord.length() * chord.dot(&facing.along).signum();
    let run_back = |s: &SurfaceGeometry, k: usize, u: &mut f64, v: &mut f64, to: (f64, f64)| {
        let (su, sv) = s.first_partials(*u, *v);
        match (lost_coordinate(s, su, sv), facing.charts[k]) {
            (Some(Axis::U), Some((du, _))) => *u = to.0 - way * du,
            (Some(Axis::V), Some((_, dv))) => *v = to.1 - way * dv,
            _ => {}
        }
    };
    let to = &next.0;
    run_back(surfaces.0, 0, &mut out.u1, &mut out.v1, (to.u1, to.v1));
    run_back(surfaces.1, 1, &mut out.u2, &mut out.v2, (to.u2, to.v2));
    out
}

/// The heading at `end` of the parabola through it that passes `next` with
/// its heading, facing the way `next` does.
fn parabolic(surfaces: Surfaces<'_>, end: &MarchSample, next: &Station) -> Option<Heading> {
    let (sample, facing) = (&next.0, next.1?);
    let chord = sample.point - end.point;
    let length = chord.length();
    // Travelling from `end` or to it, `facing` says which.
    let sign = chord.dot(&facing.along).signum();
    let along = (chord * (2.0 * sign / length) - facing.along).normalized()?;
    let chart = |k: usize, s: &SurfaceGeometry, at: (f64, f64), to: (f64, f64)| {
        let (su, sv) = s.first_partials(at.0, at.1);
        velocity_on(s, (su, sv), &along).or_else(|| {
            let (du, dv) = facing.charts[k]?;
            let secant = |a: f64, b: f64| 2.0 * sign * (b - a) / length;
            Some((secant(at.0, to.0) - du, secant(at.1, to.1) - dv))
        })
    };
    Some(Heading {
        along,
        charts: [
            chart(0, surfaces.0, (end.u1, end.v1), (sample.u1, sample.v1)),
            chart(1, surfaces.1, (end.u2, end.v2), (sample.u2, sample.v2)),
        ],
    })
}

/// How far the span between two stations strays, and the span, where that
/// is past what a curve through them may and past what they stand off it.
fn strays<'a>(
    surfaces: Surfaces<'a>,
    from: &'a Station,
    to: &'a Station,
    linear: f64,
) -> Option<(f64, Span<'a>)> {
    // The way the curve runs, whichever way the stations do.
    let (h0, h1) = (from.1?, to.1?);
    let forwards = (to.0.point - from.0.point).dot(&h1.along) >= 0.0;
    let ends = [(&from.0, h0), (&to.0, h1)];
    let [first, last] = if forwards { ends } else { [ends[1], ends[0]] };
    let span = Span {
        surfaces,
        holds: Holds::Crossing,
        from: first,
        to: last,
    };
    let off = span.strays()?;
    // What the surfaces lie apart at the ends, and rounding, over the sine
    // of their angle: halving brings a span no nearer than that. An end that
    // is a crossing's place stands so far off a curve that turns aside before
    // it, where the surfaces pass within the tolerance of crossing; followed
    // round the turn, the curve left the crossing at any angle at all and a
    // face was cut into the wrong pieces (FT-V 10116236). The curve bends
    // toward the end, so by up to twice what its middle says.
    let apart = |s: &MarchSample| {
        let first = surfaces.0.point_at(s.u1, s.v1);
        first.distance_to(&surfaces.1.point_at(s.u2, s.v2))
    };
    let (rounding, sine) = rounding_off(surfaces, &span.middle());
    let noise = rounding + 2.0 * apart(&from.0).max(apart(&to.0)) / sine;
    (off > noise.max(MOST_OFF * linear)).then_some((off, span))
}

/// `stations` with more solved between them wherever a span strays: the
/// ends a trim or a seam cut gave a trace were judged on no step of it.
fn held(surfaces: Surfaces<'_>, stations: Vec<Station>, linear: f64) -> Vec<Station> {
    let mut out: Vec<Station> = Vec::with_capacity(stations.len());
    for station in stations {
        if let Some(last) = out.last().cloned() {
            halve(
                surfaces,
                (&last, &station),
                linear,
                (f64::INFINITY, VAIN),
                HALVINGS,
                &mut out,
            );
        }
        out.push(station);
    }
    out
}

/// Stations inside the span `from` to `to`, halved while that brings its
/// cubic nearer the curve: a span whose ends are rounding's stays as it is.
fn halve(
    surfaces: Surfaces<'_>,
    (from, to): (&Station, &Station),
    linear: f64,
    (best, vain): (f64, usize),
    halvings: usize,
    out: &mut Vec<Station>,
) {
    let Some((off, span)) = strays(surfaces, from, to, linear) else {
        return;
    };
    let vain = if off < 0.5 * best { VAIN } else { vain - 1 };
    if vain == 0 || halvings == 0 {
        return;
    }
    let Some(middle) = middle(surfaces, &span, linear) else {
        return;
    };
    let (best, left) = ((best.min(off), vain), halvings - 1);
    halve(surfaces, (from, &middle), linear, best, left, out);
    out.push(middle.clone());
    halve(surfaces, (&middle, to), linear, best, left, out);
}

/// The curve's point halfway along `span`, solved from the feet of its
/// cubic's middle: beside a pole the charts' own middles may be half a turn
/// from it.
fn middle(surfaces: Surfaces<'_>, span: &Span<'_>, linear: f64) -> Option<Station> {
    let along = (span.to.0.point - span.from.0.point).normalized()?;
    let guess = span.middle();
    let [periods1, periods2] = march_periods(surfaces.0, surfaces.1);
    let near = [(guess.u1, guess.v1), (guess.u2, guess.v2)];
    let (u1, v1) = foot(surfaces.0, &guess.point, near[0], periods1).unwrap_or(near[0]);
    let (u2, v2) = foot(surfaces.1, &guess.point, near[1], periods2).unwrap_or(near[1]);
    let start = MarchSample {
        u1,
        v1,
        u2,
        v2,
        point: surfaces.0.point_at(u1, v1),
    };
    let sample = settled(surfaces, start, &along, linear);
    let other = surfaces.1.point_at(sample.u2, sample.v2);
    if sample.point.distance_to(&other) > linear {
        return None;
    }
    let one = heading(surfaces, &sample, 1.0)?;
    let sign = if one.along.dot(&along) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let found = heading(surfaces, &sample, sign)?;
    (found.along.dot(&along) >= ALONG_SAMPLES).then_some((sample, Some(found)))
}

/// How long the curve runs between two stations.
fn length(surfaces: Surfaces<'_>, holds: Holds, from: &Station, to: &Station) -> f64 {
    match (from.1, to.1) {
        (Some(h0), Some(h1)) => Span {
            surfaces,
            holds,
            from: (&from.0, h0),
            to: (&to.0, h1),
        }
        .length(),
        _ => from.0.point.distance_to(&to.0.point),
    }
}

/// The piecewise cubic with the given values and speeds at the parameters
/// `at`, its tangent continuous. A speed not known is the one of the
/// parabola through the neighbours, or at an end of the one meeting its
/// neighbour's speed.
fn joined(at: &[f64], stations: &[([f64; 3], Option<[f64; 3]>)]) -> NurbsCurve {
    let last = stations.len() - 1;
    let of = |f: &dyn Fn(usize) -> f64| [f(0), f(1), f(2)];
    let secant = |i: usize| {
        let h = at[i + 1] - at[i];
        of(&|k| (stations[i + 1].0[k] - stations[i].0[k]) / h)
    };
    let inner = |i: usize| {
        let (h0, h1) = (at[i] - at[i - 1], at[i + 1] - at[i]);
        let (s0, s1) = (secant(i - 1), secant(i));
        of(&|k| (s0[k] * h1 + s1[k] * h0) / (h0 + h1))
    };
    let known = |i: usize| match stations[i].1 {
        Some(speed) => speed,
        None if i > 0 && i < last => inner(i),
        // Two stations and neither's speed known: their chord.
        None => secant(i.min(last - 1)),
    };
    let speeds: Vec<[f64; 3]> = (0..=last)
        .map(|i| {
            if stations[i].1.is_some() || (i > 0 && i < last) || last == 0 {
                return known(i);
            }
            let (chord, next) = if i == 0 {
                (secant(0), known(1))
            } else {
                (secant(last - 1), known(last - 1))
            };
            of(&|k| 2.0 * chord[k] - next[k])
        })
        .collect();
    let total = at[last];
    let point = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
    let mut control_points = vec![point(stations[0].0)];
    let mut knots = vec![0.0; 4];
    for i in 0..last {
        let third = (at[i + 1] - at[i]) / 3.0;
        let (a, b) = (&stations[i].0, &stations[i + 1].0);
        control_points.push(point(of(&|k| a[k] + third * speeds[i][k])));
        control_points.push(point(of(&|k| b[k] - third * speeds[i + 1][k])));
        let knot = if i + 1 == last {
            1.0
        } else {
            at[i + 1] / total
        };
        knots.extend([knot, knot]);
    }
    control_points.push(point(stations[last].0));
    knots.extend([1.0, 1.0]);
    NurbsCurve {
        degree: 3,
        knots,
        weights: vec![1.0; control_points.len()],
        control_points,
    }
}

#[cfg(test)]
#[path = "surface_surface_through_tests.rs"]
mod tests;
