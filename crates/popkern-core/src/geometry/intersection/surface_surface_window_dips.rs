//! Stretches of a followed curve inside the caller's windows that no sample
//! of it stands in. A curve may come into one face's window and leave the
//! other's within one step, or dip into a window and back: read by its
//! samples alone it was never inside there, the stretch was trimmed away
//! with the overhang round it, and as the whole trace is taken for followed
//! no seed brought it back. A sheet's patch and a ball's wall lost 5e-3 of
//! their curve so, both its ends known edge crossings, and the boolean
//! declined (corpus QW-V 9083).

use crate::geometry::intersection::marching::marching_rules::Holds;
use crate::geometry::intersection::marching::{MarchSample, seed_on_curve};
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// The windows a curve is wanted in: u and v of the first surface, then of
/// the second, and which of them a chart's period closes.
#[derive(Clone, Copy)]
pub(super) struct Windows<'a> {
    pub surfaces: (&'a SurfaceGeometry, &'a SurfaceGeometry),
    pub ranges: [(f64, f64); 4],
    pub free: [bool; 4],
}

/// Halvings of a step before it is said to hold nothing inside: a step of
/// the size box's kilometre comes under the resolution in 37.
pub(super) const HALVINGS: usize = 40;

/// Thirds taken off a stretch in search of its deepest point in a window:
/// each leaves two thirds, forty a ten-millionth.
const THIRDS: usize = 40;

impl Windows<'_> {
    fn coordinates(s: &MarchSample) -> [f64; 4] {
        [s.u1, s.v1, s.u2, s.v2]
    }

    /// How far `s` stands past each bound of coordinate `k`: under zero
    /// inside it.
    fn past(&self, s: &MarchSample, k: usize) -> [f64; 2] {
        let (x, (lo, hi)) = (Self::coordinates(s)[k], self.ranges[k]);
        if self.free[k] {
            [f64::NEG_INFINITY; 2]
        } else {
            [lo - x, x - hi]
        }
    }

    /// The bounds `s` stands past, as bits.
    fn violated(&self, s: &MarchSample) -> u8 {
        (0..8).fold(0, |bits, i| {
            bits | (u8::from(self.past(s, i / 2)[i % 2] > 0.0) << i)
        })
    }

    pub(super) fn outside(&self, s: &MarchSample) -> bool {
        self.violated(s) != 0
    }

    /// The place `part` of the way from `a` to `b`, not solved onto the
    /// curve; a coordinate that jumps a period between them keeps `a`'s.
    pub(super) fn on_the_way(&self, a: &MarchSample, b: &MarchSample, part: f64) -> MarchSample {
        let (from, to) = (Self::coordinates(a), Self::coordinates(b));
        let at = |k: usize| {
            let (lo, hi) = self.ranges[k];
            let jumps = self.free[k] && (to[k] - from[k]).abs() > 0.5 * (hi - lo);
            let way = if jumps { 0.0 } else { to[k] - from[k] };
            from[k] + way * part
        };
        MarchSample {
            u1: at(0),
            v1: at(1),
            u2: at(2),
            v2: at(3),
            point: a.point + (b.point - a.point) * part,
        }
    }

    /// The curve's own point `part` of the way from `a` to `b`.
    pub(super) fn between(
        &self,
        a: &MarchSample,
        b: &MarchSample,
        part: f64,
        tolerance: &Tolerance,
    ) -> Option<MarchSample> {
        let near = self.on_the_way(a, b, part);
        let found = seed_on_curve(self.surfaces, &near, Holds::Crossing, tolerance)?;
        stands_between(&found, a, b, tolerance).then_some(found)
    }

    /// A point of the curve inside every window between `a` and `b`, which
    /// stand past different bounds: it has to come in over all of `a`'s
    /// before it leaves over the first of `b`'s.
    fn inside_a_step(
        &self,
        a: &MarchSample,
        b: &MarchSample,
        tolerance: &Tolerance,
    ) -> Option<MarchSample> {
        let (entering, leaving) = (self.violated(a), self.violated(b));
        let (mut a, mut b) = (a.clone(), b.clone());
        for _ in 0..HALVINGS {
            if tolerance.within_linear(a.point.distance_to(&b.point)) {
                return None;
            }
            let middle = self.between(&a, &b, 0.5, tolerance)?;
            let here = self.violated(&middle);
            match (here & entering != 0, here & leaving != 0) {
                (false, false) => return (here == 0).then_some(middle),
                (true, false) => a = middle,
                (false, true) => b = middle,
                (true, true) => return None,
            }
        }
        None
    }

    /// A point of the curve inside every window between `a` and `b`, both
    /// past the bound `i`, which the curve comes nearest between them.
    fn inside_a_dip(
        &self,
        i: usize,
        a: &MarchSample,
        b: &MarchSample,
        tolerance: &Tolerance,
    ) -> Option<MarchSample> {
        let past = |s: &MarchSample| self.past(s, i / 2)[i % 2];
        let (mut a, mut b) = (a.clone(), b.clone());
        for _ in 0..THIRDS {
            if tolerance.within_linear(a.point.distance_to(&b.point)) {
                return None;
            }
            let near = self.between(&a, &b, 1.0 / 3.0, tolerance)?;
            let far = self.between(&a, &b, 2.0 / 3.0, tolerance)?;
            for s in [&near, &far] {
                if !self.outside(s) {
                    return Some(s.clone());
                }
            }
            if past(&near) < past(&far) {
                b = far;
            } else {
                a = near;
            }
        }
        None
    }

    /// `samples` with one more in every stretch inside the windows that lies
    /// between two of them.
    pub(super) fn with_dips(
        &self,
        samples: Vec<MarchSample>,
        tolerance: &Tolerance,
    ) -> Vec<MarchSample> {
        let sides: Vec<u8> = samples.iter().map(|s| self.violated(s)).collect();
        let mut found: Vec<(usize, MarchSample)> = Vec::new();
        for k in 1..samples.len() {
            let (a, b) = (&samples[k - 1], &samples[k]);
            if sides[k - 1] == 0 || sides[k] == 0 {
                continue;
            }
            let both = sides[k - 1] & sides[k];
            let inside = if both == 0 {
                self.inside_a_step(a, b, tolerance)
            } else if both.count_ones() == 1 {
                // Nearest the bound here, and not on to either side.
                let i = both.trailing_zeros() as usize;
                let past = |j: usize| self.past(&samples[j], i / 2)[i % 2];
                let falls = k < 2 || past(k - 2) > past(k - 1);
                let rises = k + 1 >= samples.len() || past(k + 1) > past(k);
                let near = past(k - 1).min(past(k));
                let step = (k >= 2)
                    .then(|| (past(k - 2) - past(k - 1)).abs())
                    .into_iter()
                    .chain((k + 1 < samples.len()).then(|| (past(k + 1) - past(k)).abs()))
                    .fold(0.0, f64::max);
                // No nearer than it came over the steps beside.
                (falls && rises && near <= step)
                    .then(|| self.inside_a_dip(i, a, b, tolerance))
                    .flatten()
            } else {
                None
            };
            found.extend(inside.map(|s| (k, s)));
        }
        let mut samples = samples;
        for (k, s) in found.into_iter().rev() {
            samples.insert(k, s);
        }
        samples
    }
}

/// Whether `s`, on a curve through `a` and `b` a march step apart, stands
/// between them: past neither, along the way from one to the other.
pub(super) fn stands_between(
    s: &MarchSample,
    a: &MarchSample,
    b: &MarchSample,
    tolerance: &Tolerance,
) -> bool {
    let way = b.point - a.point;
    let length = way.length();
    if length <= 0.0 {
        return tolerance.within_linear(s.point.distance_to(&a.point));
    }
    let along = (s.point - a.point).dot(&way) / length;
    let slack = tolerance.linear();
    (-slack..=length + slack).contains(&along)
        && s.point.distance_to(&a.point) <= 2.0 * length + slack
}

#[cfg(test)]
#[path = "surface_surface_window_dips_tests.rs"]
mod tests;
