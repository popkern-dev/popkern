//! The smooth branches of a seam side: each pairs a knot span of its
//! pcurve with one of its surface, both polynomials run on past their
//! knots, so a branch is smooth on any interval.

use super::super::CertifyDecline;
use super::{SeamSideSource, SideState, assemble, increments};
use popkern_math::interval::Interval;
use std::ops::Div;

/// A smooth branch of a side: which pcurve span and which surface
/// span (`None` for kinds with a single smooth branch).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeamBranch {
    /// Pcurve knot span.
    pub pcurve: Option<usize>,
    /// Surface knot span `(u, v)`.
    pub surface: Option<(usize, usize)>,
}

impl SeamSideSource {
    /// The part of the s-interval `s` that `branch`'s pcurve span stands
    /// for (outward rounded); `None` when it stands for none of it.
    pub fn branch_range(&self, s: Interval, branch: SeamBranch) -> Option<Interval> {
        let Some((from, to)) = self.pcurve.span_range(branch.pcurve) else {
            return Some(s);
        };
        let (t0, t1) = (
            Interval::point(self.t_range.0),
            Interval::point(self.t_range.1),
        );
        let fraction = |t: f64| {
            let g = (Interval::point(t) - t0).div(t1 - t0);
            if self.reversed {
                Interval::point(1.0) - g
            } else {
                g
            }
        };
        let (from, to) = (from.map(fraction), to.map(fraction));
        // A pcurve may itself be stored end first.
        let backwards = self.reversed != (self.t_range.1 < self.t_range.0);
        let (from, to) = if backwards { (to, from) } else { (from, to) };
        let lo = from.map_or(f64::NEG_INFINITY, Interval::lo);
        let hi = to.map_or(f64::INFINITY, Interval::hi);
        Interval::try_new(lo, hi).ok()?.intersect(s)
    }

    /// The s-interval cut into the parts its pcurve spans stand for, each
    /// with a state per surface span it meets there. A span met only at
    /// its knot stands for that place, not for the interval beyond it: run
    /// on over a quarter circle whose next quarter starts there, it leaves
    /// the next one's points by the square of the way (1.2 mm on a 29 m
    /// rim, PK-1451).
    pub fn state_pieces(
        &mut self,
        s: Interval,
    ) -> Result<Vec<(SeamBranch, Interval, SideState)>, CertifyDecline> {
        let (t, _) = self.pcurve_parameter(s);
        let mut out = Vec::new();
        let mut parts = Vec::new();
        for pcurve in self.pcurve.spans_touching(t) {
            let whole = SeamBranch {
                pcurve,
                surface: None,
            };
            let Some(part) = self.branch_range(s, whole) else {
                continue;
            };
            parts.push(part);
            let (t, dt) = self.pcurve_parameter(part);
            let pc = self.pcurve.jet_in(t, pcurve)?;
            let (du, dv) = increments(&pc, dt);
            for surface in self.surface.spans_touching(pc.d[0].u, pc.d[0].v)? {
                let jet = self.surface.jet_in(pc.d[0].u, pc.d[0].v, surface)?;
                let state = self.with_umbilic(assemble(&jet, du, dv));
                out.push((SeamBranch { pcurve, surface }, part, state));
            }
        }
        if cover(&mut parts, s) {
            Ok(out)
        } else {
            Err(CertifyDecline::Uncovered)
        }
    }

    /// One state per smooth branch the s-interval meets: each pairs a
    /// pcurve span with a surface span, both polynomials extended over
    /// the whole interval. Every `s ∈ T` is represented exactly by the
    /// branch whose spans contain its images, and every branch is
    /// smooth on `T`, so a quantity's Taylor forms may be taken per
    /// branch and united.
    pub fn state_branches(
        &mut self,
        s: Interval,
    ) -> Result<Vec<(SeamBranch, SideState)>, CertifyDecline> {
        let (t, dt) = self.pcurve_parameter(s);
        let mut out = Vec::new();
        for pcurve in self.pcurve.spans_touching(t) {
            let pc = self.pcurve.jet_in(t, pcurve)?;
            let (du, dv) = increments(&pc, dt);
            for surface in self.surface.spans_touching(pc.d[0].u, pc.d[0].v)? {
                let jet = self.surface.jet_in(pc.d[0].u, pc.d[0].v, surface)?;
                let state = self.with_umbilic(assemble(&jet, du, dv));
                out.push((SeamBranch { pcurve, surface }, state));
            }
        }
        Ok(out)
    }

    /// State over `s` of one branch (see [`Self::state_branches`]).
    pub fn state_in(
        &mut self,
        s: Interval,
        branch: SeamBranch,
    ) -> Result<SideState, CertifyDecline> {
        if let Some((key, known, state)) = self.last_single_branch
            && key == (s.lo().to_bits(), s.hi().to_bits())
            && known == branch
        {
            return Ok(state);
        }
        let (t, dt) = self.pcurve_parameter(s);
        let pc = self.pcurve.jet_in(t, branch.pcurve)?;
        let (du, dv) = increments(&pc, dt);
        let jet = self.surface.jet_in(pc.d[0].u, pc.d[0].v, branch.surface)?;
        Ok(self.with_umbilic(assemble(&jet, du, dv)))
    }
}

/// Whether `parts` together hold all of `s`.
fn cover(parts: &mut [Interval], s: Interval) -> bool {
    parts.sort_by(|a, b| a.lo().total_cmp(&b.lo()));
    let mut reached = s.lo();
    for part in parts.iter() {
        if part.lo() > reached {
            return false;
        }
        reached = reached.max(part.hi());
    }
    !parts.is_empty() && reached >= s.hi()
}

#[cfg(test)]
#[path = "seam_branches_tests.rs"]
mod tests;
