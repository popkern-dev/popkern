//! A wave in one angle, `k₀ + k₁ cos θ + k₂ sin θ + k₃ cos 2θ + k₄ sin 2θ`,
//! and where it is zero.
//!
//! Everything the sweep asks of its lines is one: with `s = tan(θ/2)` a
//! wave is an equation of degree four in `s`, which `real_roots` solves.

use popkern_math::PortableMath;
use popkern_math::interval::Interval;
use popkern_math::periodic::angle_from;
use popkern_math::roots::{Certainty, RootError, Roots, real_roots};
use std::f64::consts::{FRAC_PI_2, PI};

/// The wave's five numbers, constant term first.
#[derive(Debug, Clone, Copy)]
pub(super) struct Wave(pub [Interval; 5]);

/// Where a wave is zero.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Zeros {
    /// It cannot be told from zero anywhere.
    Everywhere,
    /// At these angles, ascending in `[0, 2π)`; whether each is a plain
    /// crossing.
    At(Vec<(f64, bool)>),
}

/// Two zeros this close (radians), either side of where the two halves of
/// the turn meet, are one found from both.
const SAME_ZERO: f64 = 1.0e-10;

impl Wave {
    pub(super) fn first(constant: f64, cos: f64, sin: f64) -> Self {
        let p = Interval::point;
        Self([p(constant), p(cos), p(sin), p(0.0), p(0.0)])
    }

    /// A wave without a `2θ` part, its numbers ranges.
    pub(super) fn of(constant: Interval, cos: Interval, sin: Interval) -> Self {
        Self([constant, cos, sin, Interval::ZERO, Interval::ZERO])
    }

    /// The wave as seen from the angle `start`.
    pub(super) fn from_angle(&self, start: f64) -> Self {
        let [k0, c1, s1, c2, s2] = self.0;
        let turned = |c: Interval, s: Interval, by: f64| {
            let (sin, cos) = by.psin_cos();
            (c.scale(cos) + s.scale(sin), s.scale(cos) - c.scale(sin))
        };
        let ((c1, s1), (c2, s2)) = (turned(c1, s1, start), turned(c2, s2, 2.0 * start));
        Self([k0, c1, s1, c2, s2])
    }

    /// `(1 + s²)²` times the wave, `s` the tangent of half the angle.
    pub(super) fn equation(&self) -> [Interval; 5] {
        let [k0, c1, s1, c2, s2] = self.0;
        [
            k0 + c1 + c2,
            (s1 + s2.scale(2.0)).scale(2.0),
            k0.scale(2.0) - c2.scale(6.0),
            (s1 - s2.scale(2.0)).scale(2.0),
            k0 - c1 + c2,
        ]
    }

    pub(super) fn plus(self, other: Self) -> Self {
        Self(std::array::from_fn(|k| self.0[k] + other.0[k]))
    }

    pub(super) fn times(self, by: f64) -> Self {
        Self(self.0.map(|c| c.scale(by)))
    }

    /// The product of two waves without a `2θ` part.
    pub(super) fn product(self, other: Self) -> Self {
        let ([a0, a1, a2, ..], [b0, b1, b2, ..]) = (self.0, other.0);
        let half = |x: Interval| x.scale(0.5);
        Self([
            a0 * b0 + half(a1 * b1 + a2 * b2),
            a0 * b1 + a1 * b0,
            a0 * b2 + a2 * b0,
            half(a1 * b1 - a2 * b2),
            half(a1 * b2 + a2 * b1),
        ])
    }

    pub(super) fn at(&self, theta: f64) -> f64 {
        let (c, s) = (theta.pcos(), theta.psin());
        let k = self.0.map(Interval::mid);
        k[0] + k[1] * c + k[2] * s + k[3] * (c - s) * (c + s) + k[4] * 2.0 * s * c
    }

    pub(super) fn slope(&self) -> Self {
        let [_, c1, s1, c2, s2] = self.0;
        let minus = |x: Interval| x.scale(-1.0);
        Self([
            Interval::point(0.0),
            s1,
            minus(c1),
            s2.scale(2.0),
            minus(c2.scale(2.0)),
        ])
    }

    /// Every zero of the wave in one turn.
    pub(super) fn zeros(&self) -> Result<Zeros, RootError> {
        let mut found: Vec<(f64, bool)> = Vec::new();
        for (sign, start) in [(1.0, 0.0), (-1.0, PI)] {
            let [k0, c1, s1, c2, s2] = self.0;
            let equation = Self([k0, c1.scale(sign), s1.scale(sign), c2, s2]).equation();
            match real_roots(&equation, Interval::spanning(-1.0, 1.0))? {
                Roots::Everywhere => return Ok(Zeros::Everywhere),
                Roots::Brackets(brackets) => found.extend(brackets.iter().map(|b| {
                    let angle = start + 2.0 * b.place(&equation).patan();
                    let plain = b.certainty == Certainty::Simple;
                    (angle_from(angle, 0.0), plain)
                })),
            }
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let seam = |t: f64| ((t % PI) - FRAC_PI_2).abs() < 2.0 * SAME_ZERO;
        found.dedup_by(|b, a| seam(a.0) && b.0 - a.0 < SAME_ZERO);
        Ok(Zeros::At(found))
    }
}

#[cfg(test)]
#[path = "wave_tests.rs"]
mod tests;
