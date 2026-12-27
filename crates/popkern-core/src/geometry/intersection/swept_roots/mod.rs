//! A cylinder's or a cone's lines run through another cylinder, cone or
//! ball, the two standing anywhere.
//!
//! Each line meets the round surface where a quadratic in the way along it
//! is zero ([`lines::Lines::meet`]). Where branches begin, turn back, cross
//! or leave the window is found before any point is ([`branches`]), as the
//! roots of equations of degree four, so no loop is missed for being small
//! and no step jumps from one branch to another. The points between are
//! each solved for on their own ([`runs`]), and the curve laid through them
//! is held to both surfaces.

mod branches;
mod circles;
mod laying;
mod level_shift;
mod lines;
mod ring;
mod ring_boxes;
mod ring_branches;
mod ring_cells;
mod runs;
mod wave;

use super::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::Point3;
use crate::geometry::analytic_surfaces::analytic_gap;
use crate::geometry::chart::ChartDescriptor;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;
use branches::{LineRoots, NotTold, Quadratic};
use laying::Laying;
use lines::{Lines, Round};
use runs::{Run, joined};

pub(crate) use ring::sweep_ring;

/// Why the sweep gives no answer for a pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub(crate) enum SweepDeclined {
    /// Neither surface has straight lines, or the other is not round.
    #[error("neither surface has straight lines to run through the other")]
    NoLines,
    /// The window asked for has no end.
    #[error("the window along the lines has no end")]
    NoWindow,
    /// Neither surface is a ring, or the other is not round.
    #[error("neither surface is a ring round the other could cut")]
    NoRing,
    /// The ring passes through itself on the other surface.
    #[error("the ring passes through itself on the other surface")]
    ThroughItself,
    /// The surfaces come within the resolution of touching, and which it is
    /// takes a finer question than the sweep's.
    #[error("the surfaces are too close to a touch to tell")]
    NearTouch,
    /// The surfaces touch all along.
    #[error("the surfaces touch along every line")]
    TouchAllAlong,
    /// The places where branches end were not settled.
    #[error("where the branches end was not settled")]
    Unsettled,
    /// The curve laid through the points strays from the surfaces.
    #[error("the curve laid through the points strays from the surfaces")]
    Strays,
}

/// How much wider the window is made where a branch runs along its edge.
const WINDER: [f64; 3] = [1.0, 1.07, 1.19];

/// The share of the resolution within which surfaces that run level are on
/// each other as they stand.
const TOUCH_SHARE: f64 = 0.001;

/// `window` made wider about its middle.
fn wider((lo, hi): (f64, f64), by: f64) -> (f64, f64) {
    let (middle, half) = (0.5 * (lo + hi), 0.5 * (hi - lo) * by);
    (middle - half, middle + half)
}

impl From<NotTold> for SweepDeclined {
    fn from(why: NotTold) -> Self {
        match why {
            NotTold::TouchesAllRound => Self::TouchAllAlong,
            NotTold::AlongTheWindow | NotTold::Unsettled => Self::Unsettled,
            NotTold::TwoPlacesInOne => Self::NearTouch,
        }
    }
}

/// How far `p` is from `surface`, both sides of a cone's tip its.
fn gap(surface: &SurfaceGeometry, p: Point3) -> f64 {
    analytic_gap(surface, &p).unwrap_or(f64::INFINITY)
}

type Window = ((f64, f64), (f64, f64));

/// Every curve the two surfaces meet in, over the first's lines within its
/// window (widened by half) and near the second's.
pub(crate) fn sweep_lines(
    (surface1, window1): (&SurfaceGeometry, Window),
    (surface2, window2): (&SurfaceGeometry, Window),
    tolerance: &Tolerance,
) -> Result<Vec<SurfaceSurfaceIntersection>, SweepDeclined> {
    let first = Sweep::new((surface1, window1), (surface2, window2), tolerance);
    let second = Sweep::new((surface2, window2), (surface1, window1), tolerance);
    // The lines that all pass through the other are the better ones: each
    // branch then goes once round and never turns back.
    let (sweep, swapped) = match (first, second) {
        (Some(a), Some(b)) if b.before(&a) => (b, true),
        (Some(a), _) => (a, false),
        (None, Some(b)) => (b, true),
        (None, None) => return Err(SweepDeclined::NoLines),
    };
    sweep.curves(swapped)
}

struct Sweep<'a> {
    lines: Lines,
    quadratic: Quadratic,
    /// The surface whose lines are run, and the round one.
    surfaces: (&'a SurfaceGeometry, &'a SurfaceGeometry),
    windows: (Window, Window),
    tolerance: &'a Tolerance,
}

impl<'a> Sweep<'a> {
    fn new(
        (ruled, window): (&'a SurfaceGeometry, Window),
        (other, other_window): (&'a SurfaceGeometry, Window),
        tolerance: &'a Tolerance,
    ) -> Option<Self> {
        let (lines, round) = (Lines::of(ruled)?, Round::of(other)?);
        Some(Self {
            lines,
            quadratic: Quadratic::new(lines.meet(&round)),
            surfaces: (ruled, other),
            windows: (window, other_window),
            tolerance,
        })
    }

    /// Whether to run these lines before the other surface's: the same
    /// choice whichever surface is named first.
    fn before(&self, other: &Self) -> bool {
        let key = |s: &Self| (!s.quadratic.always_twice(), s.lines.through_one_tip());
        let numbers = |a: &Self, b: &Self| {
            let pairs = a.lines.order().into_iter().zip(b.lines.order());
            pairs.map(|(x, y)| x.total_cmp(&y)).find(|c| c.is_ne())
        };
        let by_key = key(self).cmp(&key(other));
        by_key
            .then_with(|| numbers(self, other).unwrap_or(std::cmp::Ordering::Equal))
            .is_lt()
    }

    fn curves(&self, swapped: bool) -> Result<Vec<SurfaceSurfaceIntersection>, SweepDeclined> {
        let singular = self.singular_places();
        let reach = self.tolerance.linear_reach();
        let window = self.lines.window(self.windows.0.1, 16.0 * reach);
        let widest = wider(window, WINDER[WINDER.len() - 1]);
        let gap = |theta: f64, t: f64| gap(self.surfaces.1, self.lines.point(theta, t));
        let least = TOUCH_SHARE * self.tolerance.linear();
        let (quadratic, shifted) = self.quadratic.touching(widest, &gap, (least, reach))?;
        let runs = self.runs((&quadratic, window), &singular)?;
        let roots = LineRoots {
            lines: &self.lines,
            quadratic: &quadratic,
        };
        let laying = Laying {
            roots: &roots,
            swept: (self.surfaces.0, self.windows.0),
            other: (self.surfaces.1, self.windows.1),
            chart: &|s| (s.theta, self.lines.v(s.root)),
            angles: &|p| [self.lines.chart_of(p).0, 0.0],
            keep_rows: false,
            shifted,
            tolerance: self.tolerance,
            swapped,
        };
        let mut out = Vec::new();
        for run in runs {
            if let Some(curve) = laying.laid(&run)? {
                out.push(SurfaceSurfaceIntersection::Curve(Box::new(curve)));
            }
        }
        Ok(out)
    }

    /// The branches joined, over the window or one a little wider.
    fn runs(
        &self,
        (quadratic, window): (&Quadratic, (f64, f64)),
        singular: &[(f64, f64, f64)],
    ) -> Result<Vec<Run>, SweepDeclined> {
        let reach = self.tolerance.linear_reach();
        let touches =
            |theta: f64, t: f64| gap(self.surfaces.1, self.lines.point(theta, t)) <= reach;
        if !(window.0.is_finite() && window.1.is_finite()) {
            return Err(SweepDeclined::NoWindow);
        }
        for by in WINDER {
            match quadratic.stretches(wider(window, by), &touches, singular) {
                Ok(stretches) => return Ok(joined(&stretches)),
                Err(NotTold::AlongTheWindow) => {}
                Err(why) => return Err(why.into()),
            }
        }
        Err(SweepDeclined::Unsettled)
    }

    /// The tips and poles of either surface lying on both, as the lines
    /// hold them, with the span of `t` within which a branch passes there.
    fn singular_places(&self) -> Vec<(f64, f64, f64)> {
        let reach = self.tolerance.linear_reach();
        let on_round = ChartDescriptor::of(self.surfaces.1, self.tolerance);
        let places = on_round.singular_rows.iter().map(|row| row.point);
        places
            .filter(|&p| gap(self.surfaces.0, p) <= reach)
            .map(|p| {
                let (theta, t) = self.lines.chart_of(p);
                (theta, t, 1.0e3 * reach)
            })
            .collect()
    }
}

#[cfg(test)]
#[path = "ruled_sweep_tests.rs"]
mod tests;
