//! The point of a NURBS curve nearest a given one, found and not guessed at.
//!
//! Between two knots the curve lies in the box round the few control points
//! that shape it there, so a stretch whose box is farther than a point
//! already found holds nothing nearer. The stretches are searched nearest box
//! first until that is true of the rest. Newton from five even parameters, as
//! this was, missed the point altogether on a long fitted curve: a loop of
//! 1,535 spans round a cylinder was said to stand off two points it runs
//! through, and was never cut at the cylinder's seam (corpus YS-V 10106144).

use super::NurbsCurve;
use crate::geometry::Point3;
use crate::geometry::curve::CurveEval as _;

/// The least steps a stretch between two knots is read in.
const STEPS: usize = 8;
/// Halvings or better of a bracket: down to the last bit of the parameter.
const ROUNDS: usize = 80;

/// The nearest point so far.
struct Best {
    t: f64,
    off: f64,
    /// What rounding is worth: two places as near as this tie, the first
    /// found standing. A ring's start and end are such a pair.
    rounding: f64,
}

impl Best {
    fn offer(&mut self, t: f64, off: f64) {
        if off + self.rounding < self.off {
            (self.t, self.off) = (t, off);
        }
    }
}

impl NurbsCurve {
    /// The parameter within `[lo, hi]`, inside the curve's range, at which it
    /// comes nearest `p`.
    pub(crate) fn nearest_between(&self, p: &Point3, (lo, hi): (f64, f64)) -> f64 {
        let off = |t: f64| self.point_at(t).distance_to(p);
        let extent = p.x.abs().max(p.y.abs()).max(p.z.abs());
        let mut best = Best {
            t: lo,
            off: off(lo),
            rounding: 4.0 * f64::EPSILON * extent,
        };
        best.offer(hi, off(hi));
        let mut stretches: Vec<(f64, (f64, f64))> = (self.degree..self.control_points.len())
            .filter_map(|k| {
                let (a, b) = (self.knots[k].max(lo), self.knots[k + 1].min(hi));
                (a < b).then(|| (self.box_distance(k, p), (a, b)))
            })
            .collect();
        stretches.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (least, stretch) in stretches {
            if least >= best.off {
                break;
            }
            self.search(p, stretch, &mut best);
        }
        best.t
    }

    /// How far `p` stands from the box of the control points between knots
    /// `k` and `k + 1`; nothing is known where a weight is not positive.
    fn box_distance(&self, k: usize, p: &Point3) -> f64 {
        let shaping = k - self.degree..=k;
        if self.weights[shaping.clone()].iter().any(|w| *w <= 0.0) {
            return 0.0;
        }
        let points = &self.control_points[shaping];
        let gap = |of: fn(&Point3) -> f64| {
            let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
            for x in points.iter().map(of) {
                (min, max) = (min.min(x), max.max(x));
            }
            (min - of(p)).max(of(p) - max).max(0.0)
        };
        let (x, y, z) = (gap(|q| q.x), gap(|q| q.y), gap(|q| q.z));
        (x * x + y * y + z * z).sqrt()
    }

    /// Offers every place in `[a, b]` the curve comes nearest `p` at.
    fn search(&self, p: &Point3, (a, b): (f64, f64), best: &mut Best) {
        let steps = STEPS.max(4 * self.degree);
        let read: Vec<(f64, f64)> = (0..=steps)
            .map(|k| a + (b - a) * k as f64 / steps as f64)
            .map(|t| (t, self.point_at(t).distance_to(p)))
            .collect();
        for k in 0..=steps {
            let (t, off) = read[k];
            let (before, after) = (read[k.saturating_sub(1)], read[(k + 1).min(steps)]);
            if off > before.1 || off > after.1 {
                continue;
            }
            best.offer(t, off);
            let t = self.foot_between(p, (before.0, after.0), t);
            best.offer(t, self.point_at(t).distance_to(p));
        }
    }

    /// The parameter between `lo` and `hi` where the way to `p` stands square
    /// to the curve; `start` where it does so nowhere between.
    fn foot_between(&self, p: &Point3, (mut lo, mut hi): (f64, f64), start: f64) -> f64 {
        // Negative while the curve closes in on `p`.
        let parting = |t: f64| self.derivative_at(t, 1).dot(&(self.point_at(t) - *p));
        // At a corner the curve's way is the one it leaves by; the way it comes
        // in by is read just before.
        let (mut at_lo, mut at_hi) = (parting(lo), parting(hi.next_down()));
        if !(at_lo < 0.0 && at_hi > 0.0) {
            return start;
        }
        // Inside the bracket from the start: an end may be a corner, where the
        // way read is that of the piece past it.
        let mut t = lo;
        for round in 0..ROUNDS {
            // The chord's zero, and the middle in turn: where the chord only
            // ever moves one end the bracket still halves.
            let chord = lo + (hi - lo) * (at_lo / (at_lo - at_hi));
            let middle = 0.5 * (lo + hi);
            let next = if round % 3 == 2 || !(chord > lo && chord < hi) {
                middle
            } else {
                chord
            };
            if next == t || next <= lo || next >= hi {
                break;
            }
            t = next;
            let here = parting(t);
            if here == 0.0 {
                break;
            }
            if here < 0.0 {
                (lo, at_lo) = (t, here);
            } else {
                (hi, at_hi) = (t, here);
            }
        }
        t
    }
}

#[cfg(test)]
#[path = "nearest_tests.rs"]
mod tests;
