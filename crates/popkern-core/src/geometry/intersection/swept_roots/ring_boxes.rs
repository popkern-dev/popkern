//! Roots told apart in a small box of both angles.
//!
//! The brackets of a whole circle are taken over ranges of its numbers, and
//! those ranges forget that the numbers move together. Where the curve is
//! small (a cone's tip all but on the ring) that costs cells without end.
//! In a box round one place the equation is its value, slopes and bends
//! there, and what is left out is bounded: it is a sum of waves of at most
//! two turns, so no third slope passes eight times the sum of their sizes.

use super::circles::{Circles, Jet};
use super::ring_cells::Bracket;
use popkern_math::interval::Interval;
use std::f64::consts::TAU;

/// How often the angles `φ` of a cell are halved.
const HALVINGS: u32 = 9;
/// A box this much narrower in `φ` than the cell is wide tells no more.
const THINNEST: f64 = 0.125;
/// Rounding in the value and the slopes, a share of the waves' sizes.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// What an equation is over a box.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Over {
    Above,
    Below,
    Rising,
    Falling,
}

/// The equation of [`Circles`] with the bound its boxes need.
pub(super) struct Boxes<'a> {
    pub circles: &'a Circles,
    size: f64,
}

impl<'a> Boxes<'a> {
    pub(super) fn new(circles: &'a Circles) -> Self {
        let whole = circles.wave(Interval::spanning(0.0, TAU));
        Self {
            circles,
            size: whole.0.iter().map(|k| k.mag()).sum(),
        }
    }

    /// The roots over the cell `span` between the angles `from` and `to`,
    /// each in a bracket it is alone in; `None` where they are not told
    /// apart, or one may be at either end.
    pub(super) fn roots(&self, span: (f64, f64), (from, to): (f64, f64)) -> Option<Vec<Bracket>> {
        // The sign at either end, over the whole cell.
        let sign_at = |phi: f64| match self.over(span, (phi, phi)) {
            Some(over @ (Over::Above | Over::Below)) => Some(over),
            Some(Over::Rising | Over::Falling) | None => None,
        };
        let (first, last) = (sign_at(from)?, sign_at(to)?);
        let mut parts = Vec::new();
        self.part(span, (from, to), HALVINGS, &mut parts)?;
        parts.push((last, (to, to)));
        let mut out = Vec::new();
        let (mut before, mut start) = (first, from);
        for (over, (lo, hi)) in parts {
            match over {
                Over::Above | Over::Below => {
                    if before != over {
                        out.push(Bracket {
                            lo: start,
                            hi: lo,
                            alone: true,
                        });
                    }
                    (before, start) = (over, hi);
                }
                Over::Rising | Over::Falling => {}
            }
        }
        Some(out)
    }

    /// `φ`'s range in parts over each of which the equation keeps its sign,
    /// or only rises, or only falls.
    fn part(
        &self,
        span: (f64, f64),
        (lo, hi): (f64, f64),
        halvings: u32,
        out: &mut Vec<(Over, (f64, f64))>,
    ) -> Option<()> {
        if let Some(over) = self.over(span, (lo, hi)) {
            out.push((over, (lo, hi)));
            return Some(());
        }
        if halvings == 0 || hi - lo < THINNEST * (span.1 - span.0) {
            return None;
        }
        let middle = 0.5 * (lo + hi);
        self.part(span, (lo, middle), halvings - 1, out)?;
        self.part(span, (middle, hi), halvings - 1, out)
    }

    fn over(&self, (t0, t1): (f64, f64), (p0, p1): (f64, f64)) -> Option<Over> {
        let (a, b) = (0.5 * (t1 - t0), 0.5 * (p1 - p0));
        let Jet {
            value,
            first: [t, p],
            second: [tt, tp, pp],
        } = self.circles.jet(0.5 * (t0 + t1), 0.5 * (p0 + p1));
        let third = 8.0 * self.size + self.circles.shifts.third((t0, t1));
        let noise = ROUNDING * self.size;
        let moves = t.abs() * a
            + p.abs() * b
            + 0.5 * (tt.abs() * a * a + pp.abs() * b * b)
            + tp.abs() * a * b
            + third * (a + b).powi(3) / 6.0
            + noise;
        if value.abs() > moves {
            return Some(if value > 0.0 {
                Over::Above
            } else {
                Over::Below
            });
        }
        let turns = tp.abs() * a + pp.abs() * b + third * (a + b).powi(2) / 2.0 + noise;
        (p.abs() > turns).then_some(if p > 0.0 { Over::Rising } else { Over::Falling })
    }
}

#[cfg(test)]
#[path = "ring_boxes_tests.rs"]
mod tests;
