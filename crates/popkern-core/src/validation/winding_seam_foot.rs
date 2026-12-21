//! A ball face's side, read where its seam meets its boundary (PK-1397).
//!
//! A seam is a slit inside its face. Where the loop runs along it to its
//! foot on the boundary and leaves along the boundary, the face lies on the
//! seam's side there, so the boundary's left step (flag-folded normal up)
//! points the seam's way, and likewise where the loop arrives along the
//! boundary and turns up the seam. The reading is local: which poles the
//! face holds, and how far its boundary runs from them, do not enter.

use crate::geometry::Vec3;
use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, HalfEdgeHandle};

/// The cosine between the left step and the seam under which the foot
/// decides nothing: the seam runs along the boundary there.
const DECISIVE: f64 = 0.05;

impl BRep {
    /// `Some(honest)` where every foot of `face`'s seam on the rest of its
    /// loop `members` says the same, else `None`.
    pub(super) fn seam_foot_witness(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        orientation: bool,
        members: &[HalfEdgeHandle],
    ) -> Option<bool> {
        let mut read: Option<bool> = None;
        for (k, &he) in members.iter().enumerate() {
            let next = members[(k + 1) % members.len()];
            let seam = (self.is_seam_use(he, face), self.is_seam_use(next, face));
            if seam.0 == seam.1 {
                continue;
            }
            let (arriving, leaving) = (self.use_tangent(he, true)?, self.use_tangent(next, false)?);
            // The way up the seam from its foot, and the boundary's run.
            let (up, along) = if seam.0 {
                (arriving * -1.0, leaving)
            } else {
                (leaving, arriving)
            };
            let foot = self
                .vertices
                .get(self.half_edges.get(next)?.origin)?
                .position;
            let (u, v) = surface.closest_point(&foot)?;
            let normal =
                surface.normal_at(u, v).normalized()? * if orientation { 1.0 } else { -1.0 };
            let toward = normal.cross(&along).dot(&up);
            if toward.abs() < DECISIVE || read.is_some_and(|r| r != (toward > 0.0)) {
                return None;
            }
            read = Some(toward > 0.0);
        }
        read
    }

    /// The unit tangent of the use `he`, its own way, at its end (`end`) or
    /// its start.
    fn use_tangent(&self, he: HalfEdgeHandle, end: bool) -> Option<Vec3> {
        let h = self.half_edges.get(he)?;
        let edge = self.edges.get(h.edge)?;
        let c = edge.curve.as_ref()?;
        let (a, b) = (c.geometry.point_at(c.t_start), c.geometry.point_at(c.t_end));
        let forward = if a.distance_to(&b) <= Tolerance::default().linear() {
            edge.half_edge == he
        } else {
            let o = self.vertices.get(h.origin)?.position;
            o.distance_to(&a) <= o.distance_to(&b)
        };
        let t = if forward == end { c.t_end } else { c.t_start };
        let run = if forward == (c.t_end >= c.t_start) {
            1.0
        } else {
            -1.0
        };
        Some(c.geometry.tangent_at(t).normalized()? * run)
    }

    /// Whether `face` lies on both sides of the edge `he` uses: a seam.
    pub(super) fn is_seam_use(&self, he: HalfEdgeHandle, face: FaceHandle) -> bool {
        self.half_edges
            .get(he)
            .and_then(|h| self.half_edges.get(h.mate()?))
            .and_then(|m| self.loops.get(m.loop_))
            .is_some_and(|l| l.face == face)
    }
}
