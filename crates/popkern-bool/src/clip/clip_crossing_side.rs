//! The record's signed side of a boundary edge, read off the edge's
//! own pcurve, for the duplicate-report collapse (PK-1311).
//!
//! Where a record crosses a boundary edge at a shallow angle the
//! curve x curve intersector reports the crossing several times, spread
//! along the record by up to `tol / sin θ` (a cone crossing a cap's rim
//! at 0.025 rad: four reports over 9.8e-6 of the record's span at one
//! crossing, fourteen over 1.2e-5 at the next). The collapse decided
//! whether such a group flips in/out with the face's polygon containment,
//! whose sagitta band swallows a lens a few 1e-5 deep: a record leaving
//! a cap's rim and rejoining it 0.0098 further on (a lens 7e-5 deep, the
//! cone crossing the rim three times beside a tangent crossing, scene 80)
//! read outside on both sides of each crossing, the groups kept their
//! reports, the clip kept the excursion outside the rim, and the walk ran
//! that piece out and back (a loop-successor decline).
//!
//! Here a group is the run of same-edge reports between which the record
//! stays within the tangency band of the edge in 3D (one crossing's
//! spread, however wide in the parameter), and its flip is the record's
//! signed side of the edge's pcurve (fitted within a ten-thousandth of
//! the tolerance) just past the group at both ends, read only where the
//! probe lies beyond the linear reach of the edge in 3D: within it the
//! record is on the edge (PK-1131) and its side is no evidence. Non-
//! periodic charts only: a periodic boundary's pcurve branch need not
//! share the record's, so its side is no chart-local fact there (the
//! polygon decides, as before).

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use super::clip_uv::UvCrossing;

/// Bisection steps locating a spread group's sign change.
const SIDE_BISECTIONS: usize = 60;

/// The boundary edges' tight pcurves on one face, for side readings.
pub(super) struct EdgeSides<'a> {
    surface: &'a SurfaceGeometry,
    curve_uv: &'a NurbsCurve,
    pcurves: Vec<(HalfEdgeHandle, NurbsCurve)>,
    tolerance: &'a Tolerance,
}

impl<'a> EdgeSides<'a> {
    /// The sides of the edges `crossings` report on; `None` on a periodic
    /// chart or a face without a surface or a uv boundary.
    pub(super) fn new(
        brep: &'a BRep,
        face: FaceHandle,
        curve_uv: &'a NurbsCurve,
        crossings: &[UvCrossing],
        tolerance: &'a Tolerance,
    ) -> Option<Self> {
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let (pu, pv) =
            popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
        if pu.is_some() || pv.is_some() {
            return None;
        }
        let boundary = crate::clip::face_uv_boundary(brep, face)?;
        let mut pcurves: Vec<(HalfEdgeHandle, NurbsCurve)> = Vec::new();
        for c in crossings {
            if pcurves.iter().any(|(h, _)| *h == c.boundary_he) {
                continue;
            }
            if let Some((h, pc)) = boundary.iter().find(|(h, _)| *h == c.boundary_he) {
                pcurves.push((*h, super::clip_crossing_reports::tight_nurbs(pc, tolerance)));
            }
        }
        Some(Self {
            surface,
            curve_uv,
            pcurves,
            tolerance,
        })
    }

    fn pcurve(&self, he: HalfEdgeHandle) -> Option<&NurbsCurve> {
        self.pcurves.iter().find(|(h, _)| *h == he).map(|(_, p)| p)
    }

    /// The record's signed side of edge `he` at its parameter `t`, the
    /// 3D distance from the edge there, and the edge's parameter.
    fn side(&self, he: HalfEdgeHandle, t: f64) -> Option<(f64, f64, f64)> {
        let pcurve = self.pcurve(he)?;
        let q = self.curve_uv.point_at(t);
        let tb = crate::curve_projection::project_onto_curve_dense(pcurve, &q)?;
        let (b, tan) = (pcurve.point_at(tb), pcurve.tangent_at(tb));
        let s = tan.x * (q.y - b.y) - tan.y * (q.x - b.x);
        let d = self
            .surface
            .point_at(q.x, q.y)
            .distance_to(&self.surface.point_at(b.x, b.y));
        Some((s, d, tb))
    }

    /// Whether consecutive same-edge reports `a`, `b` are one crossing's
    /// spread: the record between them stays within the edge's tangency
    /// band in 3D.
    pub(super) fn joined(&self, a: &UvCrossing, b: &UvCrossing) -> bool {
        a.boundary_he == b.boundary_he
            && self.pcurve(a.boundary_he).is_some_and(|pc| {
                !super::clip_crossing_reports::pair_parts(
                    self.surface,
                    pc,
                    self.curve_uv,
                    &[a.clone(), b.clone()],
                    self.tolerance,
                )
            })
    }

    /// Whether the record is on opposite sides of edge `he` at `before`
    /// and `after`; `None` when either reading lies within the linear
    /// reach of the edge or on it.
    pub(super) fn flips(&self, he: HalfEdgeHandle, before: f64, after: f64) -> Option<bool> {
        let reach = self.tolerance.linear_reach();
        let (sa, da, _) = self.side(he, before)?;
        let (sb, db, _) = self.side(he, after)?;
        if da <= reach || db <= reach || sa == 0.0 || sb == 0.0 {
            return None;
        }
        Some(sa.signum() != sb.signum())
    }

    /// The run of reports from `i` that is one crossing's spread (same
    /// edge, the record within the edge's band between consecutive ones,
    /// at least two) when the record lies on opposite sides of the edge
    /// just past it: the index past the run and its one crossing (the
    /// bisected sign change of a spread run, else its first report).
    /// `None` otherwise: a run on one side (a graze, a record along the
    /// edge) or one whose sides cannot be read keeps the collapse's
    /// per-parameter rule and the tuned clip arms that read its reports.
    /// `window` is the record's parameter range.
    pub(super) fn collapse_spread(
        &self,
        crossings: &[UvCrossing],
        i: usize,
        window: (f64, f64),
    ) -> Option<(usize, UvCrossing)> {
        let mut end = i + 1;
        while end < crossings.len() && self.joined(&crossings[end - 1], &crossings[end]) {
            end += 1;
        }
        if end - i < 2 {
            return None;
        }
        let he = crossings[i].boundary_he;
        let (lo, hi) = (crossings[i].t_curve, crossings[end - 1].t_curve);
        let prev = if i > 0 {
            crossings[i - 1].t_curve
        } else {
            window.0
        };
        let next = crossings.get(end).map_or(window.1, |c| c.t_curve);
        let (before, after) = (0.5 * (prev + lo), 0.5 * (hi + next));
        if !self.flips(he, before, after)? {
            return None;
        }
        let spread = hi - lo >= (window.1 - window.0).abs() * 1e-5;
        let at = if spread {
            self.sign_change(he, (before, after))?
        } else {
            crossings[i].clone()
        };
        Some((end, at))
    }

    /// The crossing of edge `he` where the record's side changes between
    /// `before` and `after` (sides already known to differ), bisected.
    pub(super) fn sign_change(
        &self,
        he: HalfEdgeHandle,
        (mut a, mut b): (f64, f64),
    ) -> Option<UvCrossing> {
        let sa = self.side(he, a)?.0;
        for _ in 0..SIDE_BISECTIONS {
            let m = 0.5 * (a + b);
            if self.side(he, m)?.0.signum() == sa.signum() {
                a = m;
            } else {
                b = m;
            }
        }
        let t = 0.5 * (a + b);
        Some(UvCrossing {
            t_curve: t,
            boundary_he: he,
            t_boundary: self.side(he, t)?.2,
        })
    }
}

#[cfg(test)]
#[path = "clip_crossing_side_tests.rs"]
mod tests;
