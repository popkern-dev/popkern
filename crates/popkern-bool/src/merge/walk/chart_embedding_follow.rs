//! Continuation of a projection walk through a chart's fast sweeps
//! (PK-1184).
//!
//! A projection walk continues each sample from its neighbour and
//! unwraps it by the nearest period image, which is faithful only while
//! consecutive samples lie under half a period apart. Near a sphere's
//! pole a curve sweeps longitude fast: a circle passing 1e-4 from the
//! pole and round it turns a whole period within a stretch as short as
//! that distance, and stepped station to station its run lost the turn
//! (a 17-sample run spanning 2.99 rad where the circle spans 2 pi), the
//! seam's borders found no window and the walk kept the ball's cap
//! inside out. A step turning a periodic coordinate past a quarter
//! period is halved instead, down to the curve's parameter resolution, and
//! the run keeps the points it passed there: a parabola round a cone's tip
//! turned 5.2 rad between its end on the seam and the next sample, which
//! put that end on the seam's other side.
//!
//! Two samples alone do not say how far the run turned between them: the
//! same parabola, 2e-8 from the tip, turned 5.6 rad in one step and read as
//! 0.7 the other way. Beside a singular row the step is held to the
//! distance from the row's axis, which it cannot turn a quarter round in
//! less.
//!
//! A point on the axis itself has no angle, and what its projection reads is
//! its rounding: a run ending there keeps the angle it came in by. A ball's
//! seam read 2.3 rad of longitudes off its last picometres, the face's window
//! was laid from the least of them, and a group of arcs was placed a period
//! off.

use popkern_core::geometry::Point3;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// A projection continued from a seed point of the chart.
pub(super) type Project<'a> = dyn Fn(&Point3, (f64, f64)) -> Option<(f64, f64)> + 'a;

/// The most halvings one step may take.
const MAX_STEPS: usize = 4096;
/// A point this share of the resolution from the axis is on it.
const ON_AXIS: f64 = 1.0e-3;
/// How much longer than the distance from the axis a step straight to it may
/// be, for its own bend.
const STRAIGHT_IN: f64 = 1.5;

/// A curve followed on a chart.
pub(super) struct Followed<'a> {
    /// The curve.
    pub point: &'a dyn Fn(f64) -> Point3,
    /// Its projection on the chart, continued from a seed.
    pub project: &'a Project<'a>,
    /// The chart.
    pub surface: &'a SurfaceGeometry,
    /// The chart's periods.
    pub periods: (Option<f64>, Option<f64>),
    /// Whether u collapses on a row of the chart (a pole, a tip).
    pub singular: bool,
}

impl Followed<'_> {
    /// Whether a periodic coordinate turns past a quarter period from `a`
    /// to `b`.
    fn turns(&self, a: (f64, f64), b: (f64, f64)) -> bool {
        let (u, v) = self.periods;
        u.is_some_and(|p| (b.0 - a.0).abs() > 0.25 * p)
            || v.is_some_and(|p| (b.1 - a.1).abs() > 0.25 * p)
    }

    /// Whether the step between two points of the curve, measured by way of
    /// the curve's point `half` between them, is longer than either stands
    /// from the axis its chart turns about.
    fn may_go_round(&self, a: (Point3, (f64, f64)), half: f64, b: (Point3, (f64, f64))) -> bool {
        let (Some(from), Some(to)) = (self.off_axis(a.1), self.off_axis(b.1)) else {
            return false;
        };
        let half = (self.point)(half);
        let way = a.0.distance_to(&half) + half.distance_to(&b.0);
        let room = if self.on_axis(a.1) || self.on_axis(b.1) {
            STRAIGHT_IN
        } else {
            1.0
        };
        way > room * from.max(to)
    }

    /// How far a point of the chart stands from the axis its first angle
    /// turns about; `None` where that never closes to a point.
    fn off_axis(&self, (u, v): (f64, f64)) -> Option<f64> {
        let period = self.periods.0.filter(|_| self.singular)?;
        Some(self.surface.partial_u(u, v).length() * period / std::f64::consts::TAU)
    }

    /// Whether it stands on that axis, where it has no angle.
    fn on_axis(&self, uv: (f64, f64)) -> bool {
        let on = ON_AXIS * popkern_core::resolution::linear();
        self.off_axis(uv).is_some_and(|off| off <= on)
    }

    /// Continue `run` from its last point, at the first of `steps`, to the
    /// last of them: that point, and those passed on the way where the run
    /// turns past a quarter period between the two. `None` where a
    /// projection fails.
    pub(super) fn station(&self, steps: &[f64], run: &mut Vec<(f64, f64)>) -> Option<()> {
        let seed = *run.last()?;
        let mut passed = vec![seed];
        for w in steps.windows(2) {
            self.step((w[0], w[1]), &mut passed)?;
        }
        let end = *passed.last()?;
        if self.turns(seed, end) {
            run.extend(&passed[1..]);
        } else {
            run.push(end);
        }
        Some(())
    }

    /// The chart points of the curve from `ta`, the last of `passed`, to
    /// `tb`, each step turning a periodic coordinate by at most a quarter
    /// period. `None` where a projection fails.
    fn step(&self, (ta, tb): (f64, f64), passed: &mut Vec<(f64, f64)>) -> Option<()> {
        let floor = 1e-12 * (tb - ta).abs().max(1e-300);
        let (mut uv, mut t) = (*passed.last()?, ta);
        let mut at = (self.point)(ta);
        let mut targets = vec![tb];
        let mut steps = 0;
        while let Some(&target) = targets.last() {
            let to = (self.point)(target);
            let mut next = (self.project)(&to, uv)?;
            if self.on_axis(next) {
                next.0 = uv.0;
            }
            steps += 1;
            let half = 0.5 * (t + target);
            if (self.turns(uv, next) || self.may_go_round((at, uv), half, (to, next)))
                && (target - t).abs() > floor
                && steps < MAX_STEPS
            {
                targets.push(half);
                continue;
            }
            (uv, t, at) = (next, target, to);
            targets.pop();
            passed.push(uv);
        }
        Some(())
    }
}

#[cfg(test)]
#[path = "chart_embedding_follow_tests.rs"]
mod tests;
