//! Two surfaces within the resolution of touching, taken to touch.
//!
//! Where two surfaces run level with each other and their gap there is
//! within the resolution, they are one place, so the branches beside it
//! cross there or there is nothing. The equation says otherwise: its
//! branches turn back a few microns short, or pass each other by. So it is
//! shifted by what it lacks at the place, wholly there and less and less to
//! either side, over a width in which the branches have parted by many times
//! the gap. The shift is flat to second order at the place, which stays the
//! place it was, and never moves the curve further than the gap.

use popkern_math::interval::Interval;
use popkern_math::periodic::angle_near;

/// How far the shift reaches, in the widths of the gap it closes: its bend is
/// then under a tenth of the equation's own.
const WIDE: f64 = 8.0;
/// The widest it may be, radians: past it the equation bends too little there
/// for the place to be one.
const WIDEST: f64 = 0.25;
/// No third slope of the shift's shape passes this.
const THIRD: f64 = 192.0;

/// The equation's level at one place, taken off it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Shift {
    pub theta: f64,
    by: f64,
    pub width: f64,
}

impl Shift {
    /// The shift that brings the level `by` at `theta` to zero, `bend` how
    /// the level bends with `θ` there. `None` where it bends too little.
    pub(super) fn new(theta: f64, by: f64, bend: f64) -> Option<Self> {
        let width = WIDE * (2.0 * by.abs() / bend.abs()).sqrt();
        (width <= WIDEST).then_some(Self { theta, by, width })
    }

    /// Whether `theta` is within `more` of what the shift changes.
    pub(super) fn reaches(&self, theta: f64, more: f64) -> bool {
        (angle_near(theta, self.theta) - self.theta).abs() < self.width + more
    }

    /// The shift at `theta`, its slope and its bend: `1 − 6t⁴ + 8t⁶ − 3t⁸`
    /// of it, `t` the share of the width.
    fn at(&self, theta: f64) -> [f64; 3] {
        let t = (angle_near(theta, self.theta) - self.theta) / self.width;
        if t.abs() >= 1.0 || self.width <= 0.0 {
            return [0.0; 3];
        }
        let (s, w) = (t * t, self.width);
        [
            self.by * (1.0 + s * s * (-6.0 + s * (8.0 - 3.0 * s))),
            self.by / w * t * s * (-24.0 + s * (48.0 - 24.0 * s)),
            self.by / (w * w) * s * (-72.0 + s * (240.0 - 168.0 * s)),
        ]
    }

    /// The shift over a range of angles: it only falls with the distance.
    fn over(&self, theta: Interval) -> Interval {
        if theta.width() == 0.0 {
            return Interval::point(self.at(theta.lo())[0]);
        }
        let (middle, half) = (
            theta.mid(),
            0.5 * theta.width() * (1.0 + 4.0 * f64::EPSILON),
        );
        let off = (angle_near(middle, self.theta) - self.theta).abs();
        let shape = |off: f64| self.at(self.theta + off.max(0.0))[0];
        let (near, far) = (shape(off - half), shape(off + half));
        let rounding = 1.0 + 16.0 * f64::EPSILON;
        Interval::spanning(
            (near * rounding).min(far / rounding),
            (near * rounding).max(far / rounding),
        )
    }
}

/// Every shift of one equation.
#[derive(Debug, Clone, Default)]
pub(super) struct Shifts(pub Vec<Shift>);

impl Shifts {
    pub(super) fn at(&self, theta: f64) -> [f64; 3] {
        let each = self.0.iter().map(|s| s.at(theta));
        each.fold([0.0; 3], |a, b| std::array::from_fn(|k| a[k] + b[k]))
    }

    pub(super) fn over(&self, theta: Interval) -> Interval {
        self.0
            .iter()
            .fold(Interval::ZERO, |sum, s| sum + s.over(theta))
    }

    /// A bound on their third slope between two angles.
    pub(super) fn third(&self, (lo, hi): (f64, f64)) -> f64 {
        let (middle, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        let meeting = self.0.iter().filter(|s| s.reaches(middle, half));
        meeting.map(|s| THIRD * s.by.abs() / s.width.powi(3)).sum()
    }

    /// `more` as well, unless what it changes meets another's: then neither
    /// place is told from the other.
    pub(super) fn with(&mut self, more: Shift) -> Option<()> {
        for one in &self.0 {
            let same = one.reaches(more.theta, 0.0) && more.reaches(one.theta, 0.0);
            // Two places the one circle runs level at, as far off.
            if same
                && (angle_near(more.theta, one.theta) - one.theta).abs()
                    < 1.0e-9 * one.width.max(more.width)
                && (one.by - more.by).abs() <= 1.0e-3 * one.by.abs()
            {
                return Some(());
            }
            if one.reaches(more.theta, more.width) {
                return None;
            }
        }
        self.0.push(more);
        Some(())
    }
}

#[cfg(test)]
#[path = "level_shift_tests.rs"]
mod tests;
