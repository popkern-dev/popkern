//! Which way a closed set of face sides goes round its region: from
//! outside, enclosing it, or from within, the region lying about it.
//!
//! The volume the sides enclose says so by its sign, read from samples; a
//! sliver's lies under the samples' doubt, and there the winding number just
//! off a face decides, however thin the piece.

use crate::answer::{Answer, UndecidedReason};
use crate::geometry::{Point3, Vec3};
use crate::resolution::linear;
use crate::topology::{BRep, FaceHandle};

/// Steps off a face, as shares of its width: the first past a sliver's far
/// side tells nothing.
const STEPS: [f64; 4] = [1e-1, 1e-2, 1e-3, 1e-4];
/// The faces asked, the widest first.
const FACES_ASKED: usize = 4;
/// The least step off a face, in resolutions: nearer, a point is on it.
const LEAST_STEP: f64 = 10.0;

/// A place on a face to step off from.
struct Stand {
    at: Point3,
    /// Unit normal out of the region.
    out: Vec3,
    /// The face's width, the root of its sampled area.
    width: f64,
}

impl BRep {
    /// [`BRep::enclosed_folded_volume`] of face sides: each face counted
    /// with its sign, +1 where the region lies behind it, −1 where it
    /// lies in front (a closed set of sides bounding one region, read
    /// whichever way each face points). A volume within its samples' doubt
    /// takes its sign from [`Self::sides_enclose`]: a sliver 7e-5 in volume,
    /// its faces 0.02 in area, read inside out, and glued to a body its
    /// outside became a cavity (corpus CT-V 13658).
    pub fn enclosed_signed_volume(&self, sides: &[(FaceHandle, f64)]) -> Option<f64> {
        // Unsettled, the 12 × 12 reading: the enclosed cells and cavity
        // nesting need a sign to place a shell by.
        let settled = self.settled_wedge_parts(sides, 1.0e-12);
        let (wedge, magnitude, grid) = match settled {
            Some((wedge, magnitude, _, grid)) => (wedge, magnitude, grid),
            None => {
                let (wedge, magnitude, _) = self.wedge_parts(sides, 12, 1.0e-12)?;
                (wedge, magnitude, 12)
            }
        };
        let volume = Self::volume_to_call(wedge, magnitude, linear());
        let doubt = magnitude / (3.0 * grid as f64);
        if settled.is_some() && volume.is_some_and(|v| v.abs() > doubt) {
            return volume;
        }
        match self.sides_enclose(sides) {
            Answer::Known(encloses) => {
                let size = (wedge / 3.0).abs().max(f64::MIN_POSITIVE);
                Some(if encloses { size } else { -size })
            }
            Answer::Undecided(_) => volume,
        }
    }

    /// Whether the closed set of `sides` encloses its region (an outer
    /// boundary) or the region lies about it (a cavity's), by the winding
    /// number a step off a face. A step into the region from an outer
    /// boundary winds once; a step out of it from an inner one winds once
    /// backwards; neither can happen on the other kind.
    ///
    /// Undecided where every step tried passes a far side or reads no whole
    /// number.
    pub(crate) fn sides_enclose(&self, sides: &[(FaceHandle, f64)]) -> Answer<bool> {
        let mut told = Answer::Undecided(UndecidedReason::WindingUnsettled { winding: None });
        let mut stands: Vec<Stand> = sides.iter().filter_map(|&s| self.stand_on(s)).collect();
        stands.sort_by(|a, b| b.width.total_cmp(&a.width));
        for stand in stands.iter().take(FACES_ASKED) {
            for step in STEPS.map(|share| share * stand.width) {
                if step < LEAST_STEP * linear() {
                    break;
                }
                told = told.or_ask(|_| {
                    let within = self.winding_about(sides, stand.at + stand.out * -step);
                    let beyond = self.winding_about(sides, stand.at + stand.out * step);
                    match (within, beyond) {
                        (Answer::Known(1), Answer::Known(0)) => Answer::Known(true),
                        (Answer::Known(0), Answer::Known(-1)) => Answer::Known(false),
                        (w, _) => Answer::Undecided(UndecidedReason::WindingUnsettled {
                            winding: w.known().map(f64::from),
                        }),
                    }
                });
            }
        }
        told
    }

    /// The sample of the face nearest its samples' middle, to step off from.
    fn stand_on(&self, side: (FaceHandle, f64)) -> Option<Stand> {
        let mut samples: Vec<(Point3, Vec3)> = Vec::new();
        self.sample_sides(&[side], 12, 1.0e-12, &mut 0, &mut |sign, p, n| {
            samples.push((p, n * sign));
        });
        let share = 1.0 / samples.len() as f64;
        let sum = |a: Vec3, p: Vec3| a + p;
        let about = samples.first()?.0;
        let middle = about
            + samples
                .iter()
                .map(|(p, _)| (*p - about) * share)
                .fold(Vec3::new(0.0, 0.0, 0.0), sum);
        let area: f64 = samples.iter().map(|(_, n)| n.length()).sum();
        let (at, n) = samples.into_iter().min_by(|a, b| {
            a.0.distance_to(&middle)
                .total_cmp(&b.0.distance_to(&middle))
        })?;
        Some(Stand {
            at,
            out: n.normalized()?,
            width: area.sqrt(),
        })
    }
}

#[cfg(test)]
#[path = "enclosed_sense_tests.rs"]
mod tests;
