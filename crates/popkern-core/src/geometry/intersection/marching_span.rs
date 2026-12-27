//! The span between two samples of a march, and how far the smooth curve
//! laid through them strays from the surfaces' own.
//!
//! What a march returns is a cubic over each span, in space and in both
//! charts (`surface_surface_through`), never the chords between them. A step is as long as that
//! cubic allows: laid between two samples with the curve's direction at
//! each, it is compared with the curve at its middle, where a cubic with
//! the right ends strays most. Stepping so that the chords held, a circle
//! of 1 m took 62,000 samples for a curve that 350 give to the same
//! tolerance.
//!
//! The measurement also says when a step has left its branch: past a
//! tangent crossing the direction turns about, and on a branch beside
//! this one the middle lies off both.

use super::marching_linalg::solve_4x4;
use super::marching_rules::Holds;
use super::marching_touch::on_touch;
use super::{MarchSample, normals_sine};
use crate::geometry::chart::Axis;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};

/// The part of the linear tolerance a span is stepped to stray by.
const AIM: f64 = 1.0 / 32.0;
/// The part past which a span is taken again, shorter.
const REFUSE: f64 = 1.0 / 8.0;
/// The most a curve may turn over one span, as the cosine between its
/// directions at the ends: about half a radian.
const LEAST_ALIGNMENT: f64 = 0.88;
/// The windows' widths over the longest step in a chart.
const STEPS_ACROSS_WINDOW: f64 = 16.0;

/// A sample's chart coordinates: (u, v) on each surface.
pub(super) fn coordinates(s: &MarchSample) -> [f64; 4] {
    [s.u1, s.v1, s.u2, s.v2]
}

/// The curve's direction at a sample, and its charts' speeds along it.
#[derive(Clone, Copy)]
pub(crate) struct Heading {
    /// The unit direction of travel.
    pub(crate) along: Vec3,
    /// Each chart's velocity, `None` where the chart is singular.
    pub(crate) charts: [Option<(f64, f64)>; 2],
}

/// The chart velocity whose image is `along`, on the tangents `su`, `sv`.
fn chart_velocity(su: Vec3, sv: Vec3, along: &Vec3) -> Option<(f64, f64)> {
    let (e, f, g) = (su.dot(&su), su.dot(&sv), sv.dot(&sv));
    let det = e * g - f * f;
    if det <= 1e-16 * e * g || !det.is_normal() {
        return None;
    }
    let (a, b) = (along.dot(&su), along.dot(&sv));
    Some(((g * a - f * b) / det, (e * b - f * a) / det))
}

/// Which chart coordinate says nothing at a place: the whole of its window
/// maps within the resolution there (a pole's azimuth).
pub(crate) fn lost_coordinate(s: &SurfaceGeometry, su: Vec3, sv: Vec3) -> Option<Axis> {
    let ((u0, u1), (v0, v1)) = s.parameter_range();
    let lost = |tangent: Vec3, width: f64| {
        width.is_finite() && tangent.length() * width <= crate::resolution::linear()
    };
    match (lost(su, u1 - u0), lost(sv, v1 - v0)) {
        (true, false) => Some(Axis::U),
        (false, true) => Some(Axis::V),
        _ => None,
    }
}

/// [`chart_velocity`] on `s`, `None` too where a coordinate says nothing:
/// at a ball's pole rounding left the azimuth a tangent 1e-17 long, and a
/// trace ending there was given a piece winding round it 14,000 times,
/// 1.3e-3 off the ball (BW-V 16148).
pub(crate) fn velocity_on(
    s: &SurfaceGeometry,
    (su, sv): (Vec3, Vec3),
    along: &Vec3,
) -> Option<(f64, f64)> {
    match lost_coordinate(s, su, sv) {
        Some(_) => None,
        None => chart_velocity(su, sv, along),
    }
}

/// The heading at `sample`, travelling with the normals' cross product
/// (`sign` 1) or against it (-1). `None` where the surfaces are tangent to
/// rounding or a normal is lost.
pub(crate) fn heading(
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    sample: &MarchSample,
    sign: f64,
) -> Option<Heading> {
    const PARALLEL: f64 = 1e-12;
    let (su1, sv1) = s1.first_partials(sample.u1, sample.v1);
    let (su2, sv2) = s2.first_partials(sample.u2, sample.v2);
    let n1 = s1.normal_at(sample.u1, sample.v1).normalized()?;
    let n2 = s2.normal_at(sample.u2, sample.v2).normalized()?;
    let cross = n1.cross(&n2);
    let sine = cross.length();
    if sine <= PARALLEL {
        return None;
    }
    let along = cross * (sign / sine);
    Some(Heading {
        along,
        charts: [
            velocity_on(s1, (su1, sv1), &along),
            velocity_on(s2, (su2, sv2), &along),
        ],
    })
}

/// The least sine a sample's noise is read at.
pub(super) const LEAST_SINE: f64 = 1e-3;

/// How far rounding leaves a solved sample off the curve, over the sine of
/// the surfaces' angle there; and that sine.
pub(crate) fn rounding_off(
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    sample: &MarchSample,
) -> (f64, f64) {
    let sine = normals_sine(s1, s2, sample).unwrap_or(LEAST_SINE);
    let sine = sine.max(f64::EPSILON);
    let p = &sample.point;
    let size = 1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs());
    let rounding = 64.0 * f64::EPSILON * size / sine;
    (rounding, sine)
}

/// The longest step from a sample of heading `at` that moves each chart by
/// no more than its part of the window: a curve is not measured finer than
/// its ends and middle, so no step spans much of a face.
pub(super) fn step_across_windows(at: &Heading, windows: [(f64, f64); 4]) -> f64 {
    let speeds = [
        at.charts[0].map(|c| c.0),
        at.charts[0].map(|c| c.1),
        at.charts[1].map(|c| c.0),
        at.charts[1].map(|c| c.1),
    ];
    speeds
        .iter()
        .zip(windows)
        .filter_map(|(speed, (lo, hi))| {
            let speed = speed.filter(|s| s.abs() > 0.0)?;
            let width = hi - lo;
            width
                .is_finite()
                .then(|| width / (STEPS_ACROSS_WINDOW * speed.abs()))
        })
        .fold(f64::INFINITY, f64::min)
}

/// A step taken: the cubic between two samples, their chart coordinates on
/// one branch.
pub(crate) struct Span<'a> {
    pub(crate) surfaces: (&'a SurfaceGeometry, &'a SurfaceGeometry),
    /// The equations its curve holds to.
    pub(crate) holds: Holds,
    pub(crate) from: (&'a MarchSample, Heading),
    pub(crate) to: (&'a MarchSample, Heading),
}

impl Span<'_> {
    /// The arc's length, from the chord and the turn over it.
    pub(crate) fn length(&self) -> f64 {
        let chord = self.from.0.point.distance_to(&self.to.0.point);
        let turn = (self.to.1.along - self.from.1.along).length();
        chord * (1.0 + turn * turn / 24.0)
    }

    /// Whether the curve turned about over the span: a tangent crossing or
    /// another branch lies between its ends, or a corner.
    fn turned(&self) -> bool {
        self.from.1.along.dot(&self.to.1.along) < LEAST_ALIGNMENT
    }

    /// The cubic at its middle: in space, and in both charts.
    pub(crate) fn middle(&self) -> MarchSample {
        let ((a, ha), (b, hb)) = (&self.from, &self.to);
        let eighth = 0.125 * self.length();
        let middle = |x: f64, y: f64, dx: f64, dy: f64| 0.5 * (x + y) + eighth * (dx - dy);
        let chart = |k: usize, (ua, va): (f64, f64), (ub, vb): (f64, f64)| {
            let ends = ha.charts[k].zip(hb.charts[k]);
            let ((dua, dva), (dub, dvb)) = ends.unwrap_or_default();
            (middle(ua, ub, dua, dub), middle(va, vb, dva, dvb))
        };
        let (u1, v1) = chart(0, (a.u1, a.v1), (b.u1, b.v1));
        let (u2, v2) = chart(1, (a.u2, a.v2), (b.u2, b.v2));
        MarchSample {
            u1,
            v1,
            u2,
            v2,
            point: a.point + (b.point - a.point) * 0.5 + (ha.along - hb.along) * eighth,
        }
    }

    /// How far the cubic lies from the surfaces' curve at its middle, the
    /// farther of the three: in space, and through each chart. The curve
    /// there is one Newton step away. `None` where that step is singular.
    pub(crate) fn strays(&self) -> Option<f64> {
        let (a, b) = (self.from.0, self.to.0);
        match self.holds {
            Holds::Crossing => {}
            Holds::Touching { reach } => return self.strays_from_touch(reach),
        }
        let MarchSample {
            u1,
            v1,
            u2,
            v2,
            point: p,
        } = self.middle();
        let (s1, s2) = self.surfaces;
        let (p1, su1, sv1) = s1.point_and_first_partials(u1, v1);
        let (p2, su2, sv2) = s2.point_and_first_partials(u2, v2);
        let along = (b.point - a.point).normalized()?;
        let gap = p1 - p2;
        let j = [
            [su1.x, sv1.x, -su2.x, -sv2.x],
            [su1.y, sv1.y, -su2.y, -sv2.y],
            [su1.z, sv1.z, -su2.z, -sv2.z],
            [along.dot(&su1), along.dot(&sv1), 0.0, 0.0],
        ];
        let d = solve_4x4(j, [gap.x, gap.y, gap.z, (p1 - p).dot(&along)])?;
        let on = p1 - (su1 * d[0] + sv1 * d[1]);
        let off = [p, p1, p2].map(|q| q.distance_to(&on));
        Some(off[0].max(off[1]).max(off[2]))
    }

    /// [`Self::strays`] for a curve the surfaces touch along, each side
    /// against its own surface's point of it.
    fn strays_from_touch(&self, reach: f64) -> Option<f64> {
        let middle = self.middle();
        let along = (self.to.0.point - self.from.0.point).normalized()?;
        let linear = crate::resolution::linear();
        let on = on_touch(
            self.surfaces,
            &middle,
            (&middle.point, &along),
            (linear, reach + middle.point.distance_to(&self.from.0.point)),
        )?;
        let (s1, s2) = self.surfaces;
        let second = s2.point_at(on.u2, on.v2);
        let off = [
            middle.point.distance_to(&on.point),
            s1.point_at(middle.u1, middle.v1).distance_to(&on.point),
            s2.point_at(middle.u2, middle.v2).distance_to(&second),
        ];
        Some(off[0].max(off[1]).max(off[2]))
    }

    /// The verdict on the span, a step of `step`: `Ok` with the next step's
    /// length, `Err` with the length to take this one again at. `noise` is
    /// how far off the curve its samples may stand.
    pub(super) fn judge(&self, step: f64, linear: f64, noise: f64) -> Result<f64, f64> {
        if self.turned() {
            return Err(0.5 * step);
        }
        let Some(off) = self.strays() else {
            return Err(0.5 * step);
        };
        // A cubic's error goes with the fourth power of its length.
        let scale = |least: f64, most: f64| {
            let to_aim = (linear * AIM / off.max(f64::MIN_POSITIVE)).sqrt().sqrt();
            (0.9 * to_aim).clamp(least, most)
        };
        if off <= linear * AIM {
            Ok(step * scale(0.9, 3.0))
        } else if off <= noise {
            // What the samples stand off says nothing of the length.
            Ok(step)
        } else if off <= linear * REFUSE {
            Ok(step * scale(0.5, 1.0))
        } else {
            Err(step * scale(0.1, 0.5))
        }
    }

    /// Whether a span of a step of `step` joins nothing: a corner's middle
    /// lies off the curve by no more than the step, a landing on another
    /// sheet's by what separates them.
    pub(super) fn breaks(&self, step: f64) -> bool {
        self.strays().is_some_and(|off| off > 2.0 * step)
    }

    /// The part of the span at which it lies farthest outside a window both
    /// its ends stand in: a curve that leaves a face's window and comes back
    /// within one step has still left it. `None` where it stays inside.
    pub(super) fn leaves(&self, windows: [(f64, f64); 4]) -> Option<f64> {
        const STATIONS: usize = 16;
        let ((a, ha), (b, hb)) = (&self.from, &self.to);
        let length = self.length();
        let ends = coordinates(a).into_iter().zip(coordinates(b));
        let speeds = |h: &Heading| {
            let [(u1, v1), (u2, v2)] = h.charts.map(Option::unwrap_or_default);
            [u1, v1, u2, v2]
        };
        let mut worst: Option<(f64, f64)> = None;
        for (k, (x0, x1)) in ends.enumerate() {
            let (lo, hi) = windows[k];
            let width = hi - lo;
            let outside = |x: f64| (lo - x).max(x - hi) / width;
            if !width.is_finite() || outside(x0) > 0.0 || outside(x1) > 0.0 {
                continue;
            }
            let (d0, d1) = (length * speeds(ha)[k], length * speeds(hb)[k]);
            // The cubic lies within its Bezier control values.
            if outside(x0 + d0 / 3.0) <= 0.0 && outside(x1 - d1 / 3.0) <= 0.0 {
                continue;
            }
            for i in 1..STATIONS {
                let t = i as f64 / STATIONS as f64;
                let over = outside(hermite((x0, x1), (d0, d1), t));
                if over > worst.map_or(1e-9, |(w, _)| w) {
                    worst = Some((over, t));
                }
            }
        }
        worst.map(|(_, t)| t)
    }

    /// The least distance from `p` to the span's cubic.
    pub(super) fn distance_to(&self, p: &Point3) -> f64 {
        let l = self.length();
        CubicArc {
            ends: (self.from.0.point, self.to.0.point),
            speeds: (self.from.1.along * l, self.to.1.along * l),
        }
        .distance_to(p)
    }
}

/// The cubic with values `x0`, `x1` and slopes `d0`, `d1` at 0 and 1.
fn hermite((x0, x1): (f64, f64), (d0, d1): (f64, f64), t: f64) -> f64 {
    let s = 1.0 - t;
    let (b1, b2) = (x0 + d0 / 3.0, x1 - d1 / 3.0);
    s * s * s * x0 + 3.0 * s * s * t * b1 + 3.0 * s * t * t * b2 + t * t * t * x1
}

/// A cubic arc in space, by its ends and its speeds there.
#[derive(Clone, Copy)]
pub(crate) struct CubicArc {
    pub(crate) ends: (Point3, Point3),
    pub(crate) speeds: (Vec3, Vec3),
}

impl CubicArc {
    /// No point of the arc lies farther than this from its chord.
    pub(crate) fn bulge(&self) -> f64 {
        let chord = self.ends.1 - self.ends.0;
        // b1 and b2 stand a third of (speed - chord) off the chord's
        // thirds, each weighted at most 4/9.
        let off = |d: Vec3| (d - chord).length();
        (off(self.speeds.0) + off(self.speeds.1)) * 4.0 / 27.0
    }

    fn at(&self, t: f64) -> (Point3, Vec3) {
        let s = 1.0 - t;
        let (a, b) = self.ends;
        let chord = b - a;
        let (d0, d1) = self.speeds;
        let value = chord * (t * t * (3.0 - 2.0 * t)) + d0 * (t * s * s) - d1 * (t * t * s);
        let speed = chord * (6.0 * t * s) + d0 * (s * (1.0 - 3.0 * t)) + d1 * (t * (3.0 * t - 2.0));
        (a + value, speed)
    }

    /// The least distance from `p` to the arc: its foot walked in from the
    /// chord's. An arc a march laid turns by half a radian at most.
    pub(crate) fn distance_to(&self, p: &Point3) -> f64 {
        const STEPS: usize = 6;
        let (a, b) = self.ends;
        let chord = b - a;
        let squared = chord.dot(&chord);
        if squared <= 0.0 {
            return a.distance_to(p);
        }
        let mut t = ((*p - a).dot(&chord) / squared).clamp(0.0, 1.0);
        for _ in 0..STEPS {
            let (q, d) = self.at(t);
            let speed = d.dot(&d);
            if speed <= 0.0 {
                break;
            }
            let next = (t + (*p - q).dot(&d) / speed).clamp(0.0, 1.0);
            if next == t {
                break;
            }
            t = next;
        }
        self.at(t).0.distance_to(p)
    }
}

/// The first step of a march: as long as a curve of `curvature` allows,
/// or `most` where it runs straight.
pub(super) fn first_step(curvature: f64, linear: f64, most: f64) -> f64 {
    // A cubic over an arc of length h strays (h^4 k^3) / 384 from it.
    let cubed = curvature * curvature * curvature;
    if cubed > 0.0 {
        (384.0 * linear * AIM / cubed).sqrt().sqrt().min(most)
    } else {
        most
    }
}

#[cfg(test)]
#[path = "marching_span_tests.rs"]
mod tests;
