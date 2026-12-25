//! One step of a march: solved onto both surfaces, taken again shorter
//! until the curve laid over it holds (`marching_span`).

use super::MarchSample;
use super::marching_helpers::wrap_sample;
use super::marching_newton::march_project_with_iters;
use super::marching_rebranch::{MarchPeriods, rebranch_out_of_window};
use super::marching_settle::{SETTLED, settled};
use super::marching_span::{Heading, LEAST_SINE, Span, coordinates, heading, rounding_off};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// Most times one step is taken again: past sixty halvings no length is
/// left of it.
const MOST_TRIES: usize = 64;
/// Most landings on a wrong preimage in one march. One that keeps
/// converging into the extrapolated basin must stop (800k re-projections
/// on one two-start rod cut, five times its wall time).
const MOST_PHANTOMS: u32 = 8;

/// `sample` with its periodic coordinates named on their windows, there the
/// same point. A clamped closed chart runs on past its seam as its last
/// span does, not as the span the seam joins it to: over a ball's seam the
/// point stayed on the ball and its name was 3e-5 out, so every longer step
/// from it was refused and the pcurve crossed the seam twice more (SB-X3
/// 11257). It is solved again from the name.
pub(super) fn on_windows(
    surfaces: (&SurfaceGeometry, &SurfaceGeometry),
    windows: [((f64, f64), (f64, f64)); 2],
    periods: MarchPeriods,
    sample: MarchSample,
    linear: f64,
) -> MarchSample {
    let mut named = sample.clone();
    wrap_sample(&mut named, windows, periods);
    if coordinates(&named) == coordinates(&sample) {
        return named;
    }
    let first = surfaces.0.point_at(named.u1, named.v1);
    let second = surfaces.1.point_at(named.u2, named.v2);
    let off = |p: Point3| p.distance_to(&sample.point);
    if off(first).max(off(second)) <= SETTLED * linear {
        return named;
    }
    let Some(facing) = heading(surfaces, &named, 1.0) else {
        return named;
    };
    let start = MarchSample {
        point: first,
        ..named.clone()
    };
    let again = settled(surfaces, start, &facing.along, linear);
    let gap = again
        .point
        .distance_to(&surfaces.1.point_at(again.u2, again.v2));
    if gap <= linear { again } else { named }
}

/// A march's surfaces and windows, and what its steps have learnt.
pub(super) struct Stepper<'a> {
    pub(super) surfaces: (&'a SurfaceGeometry, &'a SurfaceGeometry),
    pub(super) windows: [(f64, f64); 4],
    /// The windows with those of a whole period unbounded.
    pub(super) bounded: [(f64, f64); 4],
    pub(super) periods: MarchPeriods,
    pub(super) tolerance: &'a Tolerance,
    /// Which way the march runs along the normals' cross product.
    pub(super) sign: f64,
    pub(super) phantoms: u32,
    pub(super) phantom_cache: Vec<Point3>,
}

/// A step taken.
pub(super) struct Step {
    /// The sample as its solve left it, on the branch of the one before.
    pub(super) reached: MarchSample,
    /// The same sample with a wrong preimage named rightly.
    pub(super) sample: MarchSample,
    /// The curve's heading there.
    pub(super) heading: Option<Heading>,
    /// How long the step was.
    pub(super) length: f64,
    /// How long the next may be.
    pub(super) next: f64,
}

impl Stepper<'_> {
    /// How far off the curve rounding leaves a sample.
    fn noise(&self, sample: &MarchSample) -> f64 {
        let (rounding, _) = rounding_off(self.surfaces, sample);
        rounding.min(self.tolerance.linear() / LEAST_SINE)
    }

    /// The step of `step` from `current` along `along` (unit), `facing` the
    /// curve's heading there. `None` where none solves.
    pub(super) fn take(
        &mut self,
        (current, facing): (&MarchSample, Option<Heading>),
        along: &Vec3,
        step: f64,
    ) -> Option<Step> {
        // Shorter steps move nothing the kernel can tell apart.
        let least = self.tolerance.linear();
        // A chart's row is crossed in a step this short: past it the
        // parameters start again elsewhere, and no curve follows them.
        let over_row = 1e3 * least;
        let (s1, s2) = self.surfaces;
        let mut step = step.max(least);
        for _ in 0..MOST_TRIES {
            let Some(reached) = self.solve(current, along, step) else {
                step *= 0.5;
                if step < least {
                    return None;
                }
                continue;
            };
            let heading = heading(self.surfaces, &reached, self.sign);
            let mut next = step;
            if let (Some(from), Some(to)) = (facing, heading) {
                let span = Span {
                    surfaces: self.surfaces,
                    from: (current, from),
                    to: (&reached, to),
                };
                let judged = span
                    .judge(step, least, self.noise(&reached))
                    .and_then(|next| match span.leaves(self.bounded) {
                        Some(part) => Err(part * step),
                        None => Ok(next),
                    });
                match judged {
                    Ok(length) => next = length,
                    Err(shorter) if shorter >= least => {
                        step = shorter;
                        continue;
                    }
                    // As short as steps go, and still the middle lies farther
                    // off than the step is long: no curve joins its ends.
                    Err(_) if span.breaks(step) => return None,
                    // A corner of the curve, or a crossing its guards are to
                    // end the trace at.
                    Err(_) => {}
                }
            }
            let mut sample = reached.clone();
            let [u1, v1, u2, v2] = self.windows;
            if !rebranch_out_of_window(
                s1,
                u1,
                v1,
                s2,
                u2,
                v2,
                &self.periods,
                &mut sample,
                self.tolerance,
                &mut self.phantom_cache,
            ) {
                self.phantoms += 1;
                step *= 0.5;
                if step < least || self.phantoms > MOST_PHANTOMS {
                    return None;
                }
                continue;
            }
            if step > over_row && coordinates(&sample) != coordinates(&reached) {
                step = (0.5 * step).max(over_row);
                continue;
            }
            return Some(Step {
                reached,
                sample,
                heading,
                length: step,
                next,
            });
        }
        None
    }

    /// The point of the curve in the plane across `along`, `step` ahead of
    /// `current`.
    fn solve(&self, current: &MarchSample, along: &Vec3, step: f64) -> Option<MarchSample> {
        let (s1, s2) = self.surfaces;
        let target = current.point + *along * step;
        let (sample, _) = march_project_with_iters(
            s1,
            current.u1,
            current.v1,
            s2,
            current.u2,
            current.v2,
            &target,
            along,
            self.tolerance,
        )?;
        Some(settled(
            self.surfaces,
            sample,
            along,
            self.tolerance.linear(),
        ))
    }
}

#[cfg(test)]
#[path = "marching_step_tests.rs"]
mod tests;
