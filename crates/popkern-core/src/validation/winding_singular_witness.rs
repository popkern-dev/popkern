//! Pole-side witness for faces the winding audit cannot measure
//! (PK-882).
//!
//! A loop that encircles or touches a chart pole (a cone's apex, a
//! sphere's pole) has no meaningful UV winding, so tier 1 of the audit
//! reports it indeterminate, and the tangency witness resolves it only
//! across a G1 boundary. A cone's lateral face meets its cap at a
//! crease: `BRep::cone` wired its base rim backwards for both faces for
//! its whole life with every validator green (PK-881).
//!
//! The interior-left rule needs no winding: walking a face's own
//! half-edge with the flag-folded normal up, the face lies on the left.
//! A face whose loop TOUCHES a pole spans the chart from that pole to
//! its boundary, so at the boundary point farthest (in the pole's chart
//! coordinate) from the pole, the left step must move TOWARD the pole.
//! A loop that encircles a pole without touching it leaves which pole
//! the face holds undecided, and a loop touching two poles (a full
//! sphere's seam spine) has no far side: both stay indeterminate. A
//! sphere's face is read where its seam meets its boundary instead
//! (`winding_seam_foot`): it may hold the other pole inside it and run past
//! its boundary's farthest point to it (a ball joined to a second and cut
//! by a third, flagged right, was turned inside out, generated corpus
//! SS-X3 12301, PK-1397).

use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, HalfEdgeHandle};

/// Interior samples per boundary edge searched for the far point.
const EDGE_STATIONS: usize = 8;

impl BRep {
    /// `Some(honest)` from the pole-side rule (module docs) for a face
    /// whose outer loop touches exactly one chart pole, else `None`.
    pub(super) fn singular_side_witness(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        orientation: bool,
    ) -> Option<bool> {
        let start = self.loops.get(self.faces.get(face)?.outer_loop)?.half_edge;
        let members = self.loop_half_edges(start)?;
        // The loop's samples at a singular row of the chart (a pole, an
        // apex), asked of the chart service in space: within the linear
        // tolerance of a row's point, on a row collapsing u (the far
        // side is read in v). Read by the normal's length against the
        // loop's median, a fixed fraction of the radius off the pole read
        // as the pole whatever the scale.
        let descriptor =
            crate::geometry::chart::ChartDescriptor::of(surface, &Tolerance::default());
        let mut samples = Vec::new();
        for &he in &members {
            samples.extend(self.half_edge_uv_samples(he, surface).ok()?);
        }
        let rows: Vec<f64> = samples
            .iter()
            .filter_map(|&(u, v)| {
                crate::geometry::chart::ops::singular_point_near(
                    &descriptor,
                    &surface.point_at(u, v),
                    Tolerance::default().linear(),
                )
            })
            .filter(|(_, collapses_u)| *collapses_u)
            .map(|(row, _)| row.at)
            .collect();
        let row_v = *rows.first()?;
        if rows.iter().any(|v| (v - row_v).abs() > 1.0e-6) {
            return None; // two rows: no far side
        }
        if matches!(surface, SurfaceGeometry::Sphere { .. }) {
            return self.seam_foot_witness(face, surface, orientation, &members);
        }
        // The boundary point farthest from the pole in v where the
        // boundary runs across v (its left step points mostly along v),
        // on a non-seam use with a curve. Where the boundary runs toward
        // the pole (a meridian) the left step is sideways and its sign
        // in v is noise: a corner ball's octant cut by a ball sags toward
        // its pole between its meridians, and the farthest station sat
        // on a meridian beside the corner (generated corpus SL-X 673,
        // PK-1307).
        let mut far: Option<(f64, bool)> = None;
        for &he in &members {
            let h = self.half_edges.get(he)?;
            h.mate()?;
            if self.is_seam_use(he, face) {
                continue; // both sides are this face
            }
            let Some(edge) = self.edges.get(h.edge) else {
                continue;
            };
            let Some(curve) = edge.curve.as_ref() else {
                continue;
            };
            // The use's 3-D direction: endpoints on an open edge, the
            // canonical bit on a closed one.
            let (a, b) = (
                curve.geometry.point_at(curve.t_start),
                curve.geometry.point_at(curve.t_end),
            );
            let forward = if a.distance_to(&b) <= Tolerance::default().linear() {
                edge.half_edge == he
            } else {
                let o = self.vertices.get(h.origin)?.position;
                o.distance_to(&a) <= o.distance_to(&b)
            };
            for k in 1..EDGE_STATIONS {
                let t =
                    curve.t_start + (curve.t_end - curve.t_start) * k as f64 / EDGE_STATIONS as f64;
                // A step along the use, 1e-4 of the edge's span.
                let dt = (curve.t_end - curve.t_start) * 1.0e-4 * if forward { 1.0 } else { -1.0 };
                let Some((gap, toward)) =
                    self.left_step(surface, orientation, &curve.geometry, (t, dt), row_v)
                else {
                    continue;
                };
                if far.is_none_or(|(g, _)| gap > g) {
                    far = Some((gap, toward));
                }
            }
        }
        let (gap, toward) = far?;
        (gap > (1.0e-9 * crate::tuned_scale())).then_some(toward)
    }

    /// At the boundary point `curve(t)` walked by the step `dt`: its
    /// distance from the pole row `row_v` in v, and whether the left
    /// step (flag-folded normal up) moves toward the row; `None` where
    /// the left step does not point mostly along v (within 60 degrees),
    /// so its sign in v decides nothing.
    fn left_step(
        &self,
        surface: &SurfaceGeometry,
        orientation: bool,
        curve: &crate::geometry::CurveGeometry,
        (t, dt): (f64, f64),
        row_v: f64,
    ) -> Option<(f64, bool)> {
        let p = curve.point_at(t);
        let (u, v) = surface.closest_point(&p)?;
        let step = curve.point_at(t + dt) - p;
        let tangent = step.normalized()?;
        let normal = surface.normal_at(u, v).normalized()? * if orientation { 1.0 } else { -1.0 };
        let reach = step.length().max(Tolerance::default().linear());
        let (_, v_left) = surface.closest_point(&(p + normal.cross(&tangent) * reach))?;
        // The left step's run along v, in space.
        let along_v = (v_left - v).abs() * surface.partial_v(u, v).length();
        let toward_row = (v_left - v) * (row_v - v);
        (along_v >= 0.5 * reach && toward_row.abs() > 0.0)
            .then_some(((v - row_v).abs(), toward_row > 0.0))
    }

    /// The half-edges of the loop starting at `start`, in order.
    fn loop_half_edges(&self, start: HalfEdgeHandle) -> Option<Vec<HalfEdgeHandle>> {
        let mut out = vec![start];
        let mut cur = self.half_edges.get(start)?.next;
        while cur != start {
            out.push(cur);
            cur = self.half_edges.get(cur)?.next;
            if out.len() > self.half_edges.len() {
                return None;
            }
        }
        Some(out)
    }
}

#[cfg(test)]
#[path = "winding_singular_witness_tests.rs"]
mod tests;
