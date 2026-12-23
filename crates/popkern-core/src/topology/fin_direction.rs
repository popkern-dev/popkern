//! Which way a half-edge (a fin) runs along its edge's curve: the one
//! authority for that question.
//!
//! An open edge is read off its ends: the fin leaves the curve's end
//! nearer its origin. A closed edge's ends are one vertex, so its ends
//! say nothing, and comparing them read both of a rim's fins the same
//! way (PK-1424). There the edge's convention decides (its first fin
//! runs the stored curve from `t_start` to `t_end`, its mate back), and
//! past two fins each fin's pcurve ([`BRep::fin_sense`]). An open edge
//! shrunk to a point (a face a draft closes to a line) has ends alike
//! too, and the convention decides it the same way.

use super::{BRep, HalfEdgeHandle};
use crate::answer::{Answer, UndecidedReason};
use crate::error::CoreError;
use crate::geometry::{CurveEval, CurveOnEdge, SurfaceEval};
use crate::tolerance::LINEAR_ROUNDING;

impl BRep {
    /// Whether `fin` runs its edge's curve from `t_start` to `t_end`.
    /// `None` when the fin, its edge's curve or an end is missing;
    /// undecided when the curve's ends lie alike to the fin's and no
    /// convention or pcurve tells its way (the lone fin of a closed edge
    /// whose first fin is gone).
    pub fn fin_along_curve(&self, fin: HalfEdgeHandle) -> Option<Answer<bool>> {
        let edge = self.half_edges.get(fin)?.edge;
        self.fin_along(fin, self.edges.get(edge)?.curve.as_ref()?)
    }

    /// [`BRep::fin_along_curve`] for `curve` in place of the edge's own:
    /// one about to be written on it. On a closed edge `curve` must run
    /// the first fin's way, as every stored curve does.
    pub fn fin_along(&self, fin: HalfEdgeHandle, curve: &CurveOnEdge) -> Option<Answer<bool>> {
        let data = self.half_edges.get(fin)?;
        // A boundary fin with no successor yet is read by its origin.
        let end = self.fin_end(fin);
        if end == Some(data.origin) {
            return Some(match self.fin_sense(fin) {
                Some(forward) => Answer::Known(forward),
                None => Answer::Undecided(UndecidedReason::EndsAlike { gap: 0.0 }),
            });
        }
        let origin = self.vertices.get(data.origin)?.position;
        let end = end.and_then(|v| self.vertices.get(v)).map(|v| v.position);
        let first = curve.geometry.point_at(curve.t_start);
        let last = curve.geometry.point_at(curve.t_end);
        let to_end = |p| end.map_or(0.0, |e| e.distance_to(p));
        // How much farther the ends lie paired against the curve than
        // along it.
        let gap = (origin.distance_to(&last) + to_end(&first))
            - (origin.distance_to(&first) + to_end(&last));
        let known = gap.abs() > LINEAR_ROUNDING * crate::resolution::linear();
        if known {
            return Some(Answer::Known(gap > 0.0));
        }
        // An edge shrunk to a point, or all but closed: its convention.
        let first_runs_the_curve = self.fin_is_forward(fin);
        Some(first_runs_the_curve.map_or(
            Answer::Undecided(UndecidedReason::EndsAlike { gap }),
            Answer::Known,
        ))
    }

    /// [`BRep::fin_along`] for a caller that cannot go on without it.
    ///
    /// # Errors
    ///
    /// [`CoreError::FinDirectionUnknown`] when there is no answer; an
    /// undecided one is recorded.
    pub fn require_fin_along(
        &self,
        fin: HalfEdgeHandle,
        curve: &CurveOnEdge,
    ) -> Result<bool, CoreError> {
        let unknown = || CoreError::FinDirectionUnknown(fin);
        self.fin_along(fin, curve)
            .ok_or_else(unknown)?
            .or_decline(|_| unknown())
    }

    /// Whether `fin`'s pcurve image, taken from its parameter range's
    /// start, runs its edge's curve from `t_start`: for pcurves that may
    /// be authored against their fin. Read off the image's ends; a closed
    /// curve's tie, and its pcurve runs its fin's way. `None` when a
    /// piece of it is missing or nothing tells.
    pub fn fin_image_along_curve(&self, fin: HalfEdgeHandle) -> Option<bool> {
        let data = self.half_edges.get(fin)?;
        if self.fin_end(fin) == Some(data.origin) {
            return self.fin_along_curve(fin)?.known();
        }
        let curve = self.edges.get(data.edge)?.curve.as_ref()?;
        let surface = self.faces.get(self.fin_face(fin)?)?.surface.as_ref()?;
        let pcurve = data.pcurve.as_ref()?;
        let (from, to) = pcurve.parameter_range();
        let image = |t| {
            let uv = pcurve.point_at(t);
            surface.geometry.point_at(uv.x, uv.y)
        };
        let (from, to) = (image(from), image(to));
        let first = curve.geometry.point_at(curve.t_start);
        let last = curve.geometry.point_at(curve.t_end);
        Some(
            first.distance_to(&from) + last.distance_to(&to)
                <= first.distance_to(&to) + last.distance_to(&from),
        )
    }

    /// The parameters `fin` walks its edge's curve between, in its own
    /// direction. `None` where [`BRep::fin_along_curve`] has no answer.
    pub fn fin_curve_window(&self, fin: HalfEdgeHandle) -> Option<(f64, f64)> {
        let curve = self
            .edges
            .get(self.half_edges.get(fin)?.edge)?
            .curve
            .as_ref()?;
        Some(if self.fin_along_curve(fin)?.known()? {
            (curve.t_start, curve.t_end)
        } else {
            (curve.t_end, curve.t_start)
        })
    }
}

#[cfg(test)]
#[path = "fin_direction_tests.rs"]
mod tests;
