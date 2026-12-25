//! Shrink by rebuilding (tolerant modelling contract item 7;
//! tolerant-modeling-foundations T2): a fin whose image strays past what
//! a stamp may cover is a stale or wrapped pcurve, not a tolerance.
//!
//! Measured: an imported pcurve starting at v = 0 where its revolved
//! surface's chart closes at 2π ran its image once round the surface in
//! its first span (io1-tc-214, 62 from its circle, while every point of
//! the circle lay on the image: the old one-sided measure read 4e-10); a
//! native notched flange kept a cylinder fin 0.73 off its edge. The
//! policy re-projects such a fin from its edge's curve, improve or
//! revert (the stale-pcurve repair's contract, PK-125): the rebuilt
//! pcurve is kept only where it measures better, translated to the
//! original's chart branch.

use super::brep::BRep;
use crate::geometry::pcurve::Pcurve;
use crate::topology::{EdgeHandle, HalfEdgeHandle};

impl BRep {
    /// Rebuild every fin of edge `e` whose measured deviation exceeds
    /// `past`. Returns how many fins were rebuilt.
    pub(super) fn rebuild_straying_fins(&mut self, e: EdgeHandle, past: f64) -> usize {
        let straying: Vec<HalfEdgeHandle> = self
            .edge_fins(e)
            .into_iter()
            .filter(|&h| self.fin_measure(h).is_some_and(|m| m.deviation > past))
            .collect();
        straying
            .into_iter()
            .filter(|&h| self.rebuild_fin_pcurve(h, past))
            .count()
    }

    /// Re-project fin `h`'s pcurve from its edge's curve; kept only where
    /// it measures better than the stored one (improve or revert). An
    /// unwrap is tried first and kept only where it cures the fin (within
    /// `past`, the reading that called it straying).
    fn rebuild_fin_pcurve(&mut self, h: HalfEdgeHandle, past: f64) -> bool {
        let Some(before) = self.fin_measure(h).map(|m| m.deviation) else {
            return false;
        };
        let Some(face) = self
            .half_edges
            .get(h)
            .and_then(|he| self.loops.get(he.loop_))
            .map(|l| l.face)
        else {
            return false;
        };
        // A pcurve stepping a whole chart period between control points on
        // a closed chart is unwrapped first (exact where it applies).
        if self.unwrap_fin_pcurve(h, face, before.min(past)) {
            return true;
        }
        // The recompute works on the whole face, and may draw the fins
        // beside this one on another turn of the chart: they are put back,
        // whatever becomes of this one.
        let beside = self.face_pcurves_except(face, h);
        let Some(original) = self.edit_fin_pcurve(h, Option::take).flatten() else {
            return false;
        };
        let rebuilt =
            self.recompute_pcurves_for(&[face]).is_ok() && self.half_edges[h].pcurve.is_some();
        if rebuilt {
            for (fin, fixed) in self.compute_pcurve_endpoint_fixes(face) {
                if fin == h {
                    self.set_fin_pcurve(h, Some(fixed));
                }
            }
        }
        for (fin, stored) in beside {
            if self.half_edges[fin].pcurve != stored {
                self.set_fin_pcurve(fin, stored);
            }
        }
        let after = self.fin_measure(h).map(|m| m.deviation);
        if rebuilt && after.is_some_and(|a| a < before) {
            self.snap_pcurve_to_reference_branch(h, &original);
            true
        } else {
            self.set_fin_pcurve(h, Some(original));
            false
        }
    }

    /// The pcurves of `face`'s fins but `h`, as stored.
    fn face_pcurves_except(
        &self,
        face: crate::topology::FaceHandle,
        h: HalfEdgeHandle,
    ) -> Vec<(HalfEdgeHandle, Option<Pcurve>)> {
        self.half_edges
            .iter()
            .filter(|(fin, he)| {
                *fin != h && self.loops.get(he.loop_).is_some_and(|l| l.face == face)
            })
            .map(|(fin, he)| (fin, he.pcurve.clone()))
            .collect()
    }

    /// Lift each control point of fin `h`'s NURBS pcurve to within half a
    /// chart period of the one before (the chart service's periods): an
    /// imported pcurve starting at v = 0 where its revolved surface closes
    /// at 2π ran its image once round in its first span. Kept only where
    /// the fin measures within `within`: a lift that leaves the image
    /// still straying is no repair (a closed edge's pcurve lifted onto one
    /// seam side read 0.148 against 0.171 and was kept, the seam use
    /// beside it followed it onto the same side, and the face's ring ran
    /// the wrong way round: its far cap meshed as material).
    fn unwrap_fin_pcurve(
        &mut self,
        h: HalfEdgeHandle,
        face: crate::topology::FaceHandle,
        within: f64,
    ) -> bool {
        let Some(surface) = self.faces.get(face).and_then(|f| f.surface.as_ref()) else {
            return false;
        };
        let (pu, pv) = crate::geometry::chart::ChartDescriptor::periods_of(&surface.geometry);
        if pu.is_none() && pv.is_none() {
            return false;
        }
        let Some(original) = self.half_edges[h].pcurve.clone() else {
            return false;
        };
        // A line or arc pcurve is lifted in its NURBS form.
        let mut lifted = original
            .as_nurbs()
            .cloned()
            .unwrap_or_else(|| original.to_nurbs());
        let mut changed = false;
        for i in 1..lifted.control_points.len() {
            let prev = lifted.control_points[i - 1];
            let cp = &mut lifted.control_points[i];
            for (period, value, last) in [(pu, &mut cp.x, prev.x), (pv, &mut cp.y, prev.y)] {
                let Some(p) = period.filter(|p| *p > 0.0) else {
                    continue;
                };
                while *value - last > 0.5 * p {
                    *value -= p;
                    changed = true;
                }
                while last - *value > 0.5 * p {
                    *value += p;
                    changed = true;
                }
            }
        }
        if !changed {
            return false;
        }
        // A clamped closed chart extrapolates past its domain: the lifted
        // curve is shifted by the whole period that holds most of its
        // control points inside the domain.
        let ((u0, u1), (v0, v1)) = {
            use crate::geometry::surface::SurfaceEval;
            surface.geometry.parameter_range()
        };
        let inside = |c: &[crate::geometry::Point3], du: f64, dv: f64| {
            let slack = 1e-9;
            c.iter()
                .filter(|q| {
                    (q.x + du >= u0 - slack || !u0.is_finite())
                        && (q.x + du <= u1 + slack || !u1.is_finite())
                        && (q.y + dv >= v0 - slack || !v0.is_finite())
                        && (q.y + dv <= v1 + slack || !v1.is_finite())
                })
                .count()
        };
        let shifts = |p: Option<f64>| match p {
            Some(p) => vec![-p, 0.0, p],
            None => vec![0.0],
        };
        let mut best = (0.0, 0.0, inside(&lifted.control_points, 0.0, 0.0));
        for du in shifts(pu) {
            for dv in shifts(pv) {
                let n = inside(&lifted.control_points, du, dv);
                if n > best.2 {
                    best = (du, dv, n);
                }
            }
        }
        for q in &mut lifted.control_points {
            q.x += best.0;
            q.y += best.1;
        }
        let mut candidate = Pcurve::from_nurbs(lifted);
        candidate.t_start = original.t_start;
        candidate.t_end = original.t_end;
        self.set_fin_pcurve(h, Some(candidate));
        if self.fin_measure(h).is_some_and(|m| m.deviation <= within) {
            true
        } else {
            self.set_fin_pcurve(h, Some(original));
            false
        }
    }
}
