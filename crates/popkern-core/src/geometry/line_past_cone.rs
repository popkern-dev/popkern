//! A line against a cone.
//!
//! The line is read from the place it comes nearest the apex, and its
//! equation solved there, so an origin far away costs no digits. A line
//! that enters the cone and leaves it again touches where it goes less
//! than a distance deep; one that runs steeper than the cone crosses each
//! nappe once and never touches.

use popkern_math::PortableMath;
use popkern_math::interval::Interval;
use popkern_math::roots::{root_places, window_of_every_root};

use super::Vec3;

/// A line where it passes the apex of a cone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinePastCone {
    /// The line's parameter where it is nearest the apex.
    nearest: f64,
    /// The line there, from the apex.
    near: Vec3,
    direction: Vec3,
    half_angle: f64,
    /// `|Q|² cos²α − (Q·A)²` along the line, from the nearest place:
    /// negative inside the cone.
    equation: [Interval; 3],
}

impl LinePastCone {
    /// The line `from_apex + t·direction`, its origin given from the apex
    /// of the cone about the unit `axis`. `None` for a line that does not
    /// move.
    pub fn new(from_apex: Vec3, direction: Vec3, axis: Vec3, half_angle: f64) -> Option<Self> {
        let speed_sq = direction.dot(&direction);
        if !(speed_sq > 0.0 && speed_sq.is_finite()) {
            return None;
        }
        let nearest = -from_apex.dot(&direction) / speed_sq;
        let near = from_apex + direction * nearest;
        let cos_sq = Interval::cos(Interval::point(half_angle)).sqr();
        let (up, rise) = (near.dot_enclosed(&axis), direction.dot_enclosed(&axis));
        Some(Self {
            nearest,
            near,
            direction,
            half_angle,
            equation: [
                near.dot_enclosed(&near) * cos_sq - up.sqr(),
                (near.dot_enclosed(&direction) * cos_sq - up * rise).scale(2.0),
                direction.dot_enclosed(&direction) * cos_sq - rise.sqr(),
            ],
        })
    }

    /// Where the line crosses the cone, either nappe, over `range` and
    /// ascending. Crossings that cannot be told apart are one place.
    pub fn crossings(&self, range: (f64, f64)) -> Vec<f64> {
        let window = Interval::try_new(range.0 - self.nearest, range.1 - self.nearest)
            .ok()
            .filter(|w| w.is_finite())
            // An unbounded line: a window every root lies in, or where one
            // may have run off to infinity, the other one.
            .or_else(|| window_of_every_root(&self.equation))
            .or_else(|| window_of_every_root(&self.equation[..2]));
        let Some(window) = window else {
            return Vec::new();
        };
        let places = root_places(&self.equation, window).unwrap_or_default();
        places.into_iter().map(|t| self.nearest + t).collect()
    }

    /// The places the line meets the cone over `range`: a line that goes
    /// less than `inside` into it, or passes it no more than `outside`
    /// clear, meets it once, where it comes nearest the surface.
    pub fn contacts(&self, range: (f64, f64), inside: f64, outside: f64) -> Vec<f64> {
        match self.depth() {
            Some((_, depth)) if depth < -outside => Vec::new(),
            Some((at, depth)) if depth < inside => vec![at],
            _ => self.crossings(range),
        }
    }

    /// Where a line that enters the cone and leaves it is deepest, and how
    /// deep: the equation over its slope across the surface there. `None`
    /// for a steeper line, and for one through the apex, which has no
    /// surface beside it to measure from.
    fn depth(&self) -> Option<(f64, f64)> {
        let [c, b, a] = self.equation;
        if a.lo() <= 0.0 {
            return None;
        }
        let at = -b.mid() / (2.0 * a.mid());
        let from_apex = (self.near + self.direction * at).length();
        let slope = 2.0 * from_apex * self.half_angle.psin() * self.half_angle.pcos();
        let value = c.mid() + at * (b.mid() + at * a.mid());
        let depth = -value / slope;
        depth.is_finite().then_some((self.nearest + at, depth))
    }
}

#[cfg(test)]
#[path = "line_past_cone_tests.rs"]
mod tests;
