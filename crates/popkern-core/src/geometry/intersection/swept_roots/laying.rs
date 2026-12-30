//! A curve laid through the points of a run and held to both surfaces.

use super::super::marching::MarchSample;
use super::super::surface_surface::curve_through_samples;
use super::lines::Lines;
use super::runs::{End, EndKind, Fineness, Layout, Roots, Run, Station, ends};
use super::{SweepDeclined, Window};
use crate::geometry::Point3;
use crate::geometry::chart::ChartDescriptor;
use crate::geometry::chart::ops::aligned;
use crate::geometry::curve::CurveEval;
use crate::geometry::curve_account::CurveEnd;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::surface_kind::SurfaceKind;
use crate::geometry::uv_projection::project_point_to_uv;
use crate::tolerance::Tolerance;
use popkern_math::periodic::{angle_from, angle_near};

/// The widest turn from step to step in the first layout, in radians, and
/// its shortest step in reaches: closer to a crossing the roots are known
/// only to the root of their rounding.
const FIRST_TURN: f64 = 0.1;
const SHORTEST_STEP: f64 = 100.0;
/// How often points are added where the curve strays, and the most there may
/// be of them.
const ROUNDS: usize = 32;
const MOST_POINTS: usize = 20_000;
/// The share of the resolution a laid curve may stray.
const STRAY_SHARE: f64 = 0.1;

/// What a run is laid with.
pub(super) struct Laying<'a> {
    pub roots: &'a dyn Roots,
    /// The surface whose lines or circles are run, and the other.
    pub swept: (&'a SurfaceGeometry, Window),
    pub other: (&'a SurfaceGeometry, Window),
    /// The swept surface's chart at a station.
    pub chart: &'a dyn Fn(&Station) -> (f64, f64),
    /// The angles the swept surface's chart shows a point at.
    pub angles: &'a dyn Fn(Point3) -> [f64; 2],
    /// Whether a curve that keeps out of the swept surface's window is left
    /// out: a sweep that is not held to it asks for that.
    pub keep_rows: bool,
    /// The most the surfaces stand apart at a place they are taken to touch.
    pub shifted: f64,
    pub tolerance: &'a Tolerance,
    /// Whether the swept surface is the second of the pair.
    pub swapped: bool,
}

impl Laying<'_> {
    /// The other surface's chart at a point of it, a cone's rows past its
    /// tip negative.
    fn round_chart(&self, p: Point3) -> (f64, f64) {
        match Lines::of(self.other.0) {
            Some(lines) => {
                let (theta, t) = lines.chart_of(p);
                (theta, lines.v(t))
            }
            None => project_point_to_uv(self.other.0, &p).unwrap_or((0.0, 0.0)),
        }
    }

    /// Whether a point is a tip or a pole of `surface`.
    fn singular(&self, surface: &SurfaceGeometry) -> impl Fn(Point3) -> bool {
        let chart = ChartDescriptor::of(surface, self.tolerance);
        let near = 2.0 * self.tolerance.linear_reach();
        move |p| (chart.singular_rows.iter()).any(|r| r.point.distance_to(&p) <= near)
    }

    /// The curve through a run's points, with more of them wherever it
    /// strays until it lies on both surfaces. `None` for a run that is one
    /// point, or out of the round surface's window.
    pub(super) fn laid(&self, run: &Run) -> Result<Option<CurveOnSurface>, SweepDeclined> {
        let reach = self.tolerance.linear_reach();
        // Where a chart gives no angle of its own there is none to compare.
        let (on_swept, on_other) = (self.singular(self.swept.0), self.singular(self.other.0));
        let told = |angle: f64, there: bool| if there { f64::NAN } else { angle };
        let angles = |p: Point3| {
            let ([a, b], there) = ((self.angles)(p), on_swept(p));
            let other = told(self.round_chart(p).0, on_other(p));
            [told(a, there), told(b, there), other]
        };
        let layout = Layout {
            roots: self.roots,
            angles: &angles,
        };
        let first = Fineness {
            turn: FIRST_TURN,
            least: SHORTEST_STEP * reach,
        };
        let mut stations = layout.stations(run, first);
        let start = stations[0].point;
        if stations
            .iter()
            .all(|s| s.point.distance_to(&start) <= 4.0 * reach)
        {
            return Ok(None);
        }
        let (one, two) = (self.swept.0, self.other.0);
        let pair = if self.swapped { (two, one) } else { (one, two) };
        // The curve runs halfway between surfaces taken to touch.
        let share = STRAY_SHARE * self.tolerance.linear();
        let allowed = share + 0.5 * self.shifted;
        for _ in 0..ROUNDS {
            let samples = self.samples(&layout, run, &stations);
            if !self.near_the_windows(&samples) || self.past_a_tip(&samples) {
                return Ok(None);
            }
            let curve = curve_through_samples(pair, &samples, (run.closed, curve_ends(run)))
                .map_err(|_| SweepDeclined::Strays)?;
            let strays = strays(&curve, pair, &samples);
            // Beside a tip or a pole the branch passes within the resolution
            // of it and is taken through it: there it is held to that, not to
            // a share of it. Held to the share, a crossing 5e-9 off a ball's
            // pole was laid closer and closer until its roots were rounding,
            // and the pair had no curve (corpus YS-V 381).
            let there = |i: usize| on_swept(stations[i].point) || on_other(stations[i].point);
            let limits: Vec<f64> = (0..strays.len())
                .map(|i| match there(i) || there(i + 1) {
                    true => allowed.max(reach),
                    false => allowed,
                })
                .collect();
            if strays.iter().zip(&limits).all(|(s, limit)| s <= limit) {
                return Ok(Some(curve));
            }
            let limits: Vec<f64> = limits.iter().map(|l| l - 0.5 * share).collect();
            let steps = to_split(&strays, &stations, &limits);
            stations = layout.closer(run, &stations, &steps);
            if stations.len() > MOST_POINTS {
                break;
            }
        }
        Err(SweepDeclined::Strays)
    }

    /// Whether any sample lies in the other surface's rows, and in the swept
    /// one's window if that is asked, both widened by half.
    fn near_the_windows(&self, samples: &[MarchSample]) -> bool {
        let wide = |(lo, hi): (f64, f64)| {
            let pad = 0.5 * (hi - lo).abs() + self.tolerance.linear();
            (lo - pad, hi + pad)
        };
        let within = |x: f64, (lo, hi): (f64, f64)| x > lo && x < hi;
        let turned = |x: f64, (lo, hi): (f64, f64)| angle_from(x, lo) < hi;
        let rows = wide(self.other.1.1);
        let (us, vs) = (wide(self.swept.1.0), wide(self.swept.1.1));
        samples.iter().any(|s| {
            let ((u, v), row) = if self.swapped {
                ((s.u2, s.v2), s.v1)
            } else {
                ((s.u1, s.v1), s.v2)
            };
            within(row, rows) && (!self.keep_rows || (turned(u, us) && turned(v, vs)))
        })
    }

    /// Whether every sample stands past the tip of a cone whose window ends
    /// there: on the half the window was never asked of. A curve reaching the
    /// asked half is left whole, for its caller to cut.
    fn past_a_tip(&self, samples: &[MarchSample]) -> bool {
        let reach = self.tolerance.linear_reach();
        [(self.swept, self.swapped), (self.other, !self.swapped)]
            .iter()
            .filter(|((surface, _), _)| matches!(surface.kind(), SurfaceKind::Cone))
            .any(|((_, (_, (lo, hi))), second)| {
                let row = |s: &MarchSample| if *second { s.v2 } else { s.v1 };
                (*lo >= -reach && samples.iter().all(|s| row(s) <= reach))
                    || (*hi <= reach && samples.iter().all(|s| row(s) >= -reach))
            })
    }

    /// The angle the branch leaves a tip or a pole of the other surface by,
    /// `near` it: of the rows running out from there, the one that lies in
    /// the swept surface. `near` itself where that surface lies along them
    /// all.
    ///
    /// Read off the branch beside it alone it is a little out, and a branch
    /// leaving along the chart's seam then crosses it.
    fn way_out(&self, at: &Station, near: f64) -> f64 {
        let (round, (_, v)) = (self.other.0, self.round_chart(at.point));
        let (u, w) = (self.chart)(at);
        let Some(normal) = self.swept.0.normal_at(u, w).normalized() else {
            return near;
        };
        let off = |u: f64| {
            let out = round.first_partials(u, v).1;
            out.dot(&normal) / out.length()
        };
        let mut angle = near;
        for _ in 0..4 {
            let slope = (off(angle + 1.0e-4) - off(angle - 1.0e-4)) / 2.0e-4;
            if slope.is_nan() || slope.abs() <= 1.0e-3 {
                return near;
            }
            angle -= off(angle) / slope;
        }
        // Another row lies in it half a turn on, or on a cone anywhere.
        if (angle - near).abs() < 1.0e-3 {
            angle
        } else {
            near
        }
    }

    /// The place halfway from `p` to its foot on the other surface, where the
    /// two are taken to touch.
    fn halfway(&self, p: Point3, (u, v): (f64, f64)) -> Point3 {
        if self.shifted > 0.0 {
            p + (self.other.0.point_at(u, v) - p) * 0.5
        } else {
            p
        }
    }

    /// Each station in both charts, the angles running on without a jump.
    fn samples(&self, layout: &Layout, run: &Run, stations: &[Station]) -> Vec<MarchSample> {
        let at_singular = self.singular(self.other.0);
        let chart = |p: Point3| self.round_chart(p);
        let last = stations.len() - 1;
        let mut angle: Option<f64> = None;
        let mut swept: Option<(f64, f64)> = None;
        let swept_chart = ChartDescriptor::of(self.swept.0, self.tolerance);
        let mut out = Vec::with_capacity(stations.len());
        for (k, s) in stations.iter().enumerate() {
            let (mut u, v) = chart(s.point);
            // At such a row the chart gives no angle of its own: it is the one
            // the branch comes in by.
            if at_singular(s.point) {
                let side = match k {
                    0 => Some((0, 0.0)),
                    k if k == last => Some((run.parts.len() - 1, 1.0)),
                    _ => None,
                };
                u = side.map_or_else(
                    || angle.unwrap_or(u),
                    |(part, end)| {
                        let beside =
                            |x: f64| chart(layout.station(run, (part, (end - x).abs())).point).0;
                        let one = beside(1.0e-4);
                        let (two, three) = (beside(2.0e-4), beside(3.0e-4));
                        let (two, three) = (angle_near(two, one), angle_near(three, one));
                        self.way_out(s, 3.0 * (one - two) + three)
                    },
                );
            }
            let u = angle.map_or(u, |a| angle_near(u, a));
            angle = Some(u);
            let uv = (self.chart)(s);
            let (a, b) = swept.map_or(uv, |last| aligned(&swept_chart, uv, last));
            swept = Some((a, b));
            let ((u1, v1), (u2, v2)) = if self.swapped {
                ((u, v), (a, b))
            } else {
                ((a, b), (u, v))
            };
            out.push(MarchSample {
                u1,
                v1,
                u2,
                v2,
                point: self.halfway(s.point, (u, v)),
            });
        }
        out
    }
}

/// How a run's ends stopped, as its curve says it.
fn curve_ends(run: &Run) -> [CurveEnd; 2] {
    let told = |end: End| match end.kind {
        // An open run left at a turn had its other root out of the window.
        EndKind::Turn | EndKind::Join | EndKind::Window => CurveEnd::SurfaceEdge,
        EndKind::Cross => CurveEnd::TangentPoint,
        EndKind::Singular => CurveEnd::SingularPoint,
    };
    match (run.parts.first(), run.parts.last()) {
        (Some(first), Some(last)) if !run.closed => [told(ends(first)[0]), told(ends(last)[1])],
        _ => crate::geometry::curve_account::CLOSED_ENDS,
    }
}

/// The steps to cut in two: those that stray (by half of what is allowed,
/// so that no step is left at the limit by its neighbours), and a longer one beside, whose
/// length the curve carries into them.
fn to_split(strays: &[f64], stations: &[Station], allowed: &[f64]) -> Vec<bool> {
    let long = |i: usize| stations[i].point.distance_to(&stations[i + 1].point);
    let bad = |i: usize| strays.get(i).is_some_and(|&s| s > allowed[i]);
    let beside = |i: usize, j: usize| bad(j) && 4.0 * long(i) > 3.0 * long(j);
    (0..strays.len())
        .map(|i| bad(i) || beside(i, i + 1) || (i > 0 && beside(i, i - 1)))
        .collect()
}

/// How far the curve, or either pcurve's image, strays from the surfaces
/// between each sample and the next.
fn strays(
    curve: &CurveOnSurface,
    pair: (&SurfaceGeometry, &SurfaceGeometry),
    samples: &[MarchSample],
) -> Vec<f64> {
    // The curve runs from sample to sample by the chords between them.
    let chord = |w: &[MarchSample]| w[0].point.distance_to(&w[1].point);
    let whole: f64 = samples.windows(2).map(chord).sum();
    let mut run = 0.0;
    let off = |t: f64| {
        let p = curve.curve_3d.point_at(t);
        let side = |surface: &SurfaceGeometry, pcurve: &crate::geometry::NurbsCurve| {
            let q = pcurve.point_at(t);
            surface.point_at(q.x, q.y).distance_to(&p)
        };
        side(pair.0, &curve.curve_uv1).max(side(pair.1, &curve.curve_uv2))
    };
    let step = |w: &[MarchSample]| {
        let (from, long) = (run, chord(w));
        run += long;
        let at = |share: f64| off((from + share * long) / whole);
        [0.25, 0.5, 0.75].map(at).into_iter().fold(0.0, f64::max)
    };
    samples.windows(2).map(step).collect()
}
