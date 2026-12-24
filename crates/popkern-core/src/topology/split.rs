//! Face and edge splitting operations for surface trimming.

use crate::tolerance::Tolerance;
#[path = "split_edge_at_point.rs"]
mod split_edge_at_point;
#[path = "split_face.rs"]
mod split_face;
#[path = "split_position.rs"]
mod split_position;
#[path = "split_surface_derived.rs"]
mod split_surface_derived;

use crate::error::CoreError;
use crate::topology::RadialLinks;
use crate::topology::*;

#[path = "split_results.rs"]
mod split_results;
pub use split_results::{SplitEdgeResult, SplitFaceResult};

impl BRep {
    /// Split an edge at parameter `t` (0-1), inserting a new vertex.
    ///
    /// The original edge is shortened to cover [start, split_point] and a new
    /// edge is created for [split_point, end]. All half-edge chains and loop
    /// references are kept consistent.
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if the edge handle is invalid.
    /// - [`CoreError::PreconditionFailed`] if `t` is not in (0, 1).
    pub fn split_edge(&mut self, edge: EdgeHandle, t: f64) -> Result<SplitEdgeResult, CoreError> {
        // The operator's links checked in its neighbourhood (FD2 S5).
        #[allow(clippy::redundant_closure_call)]
        // The defects already in its neighbourhood, read with its
        // arguments (checking builds only).
        let before = if crate::euler::contract::CHECKING {
            let (hes, vs): (
                Vec<crate::topology::HalfEdgeHandle>,
                Vec<crate::topology::VertexHandle>,
            ) = (self.edge_fins(edge), Vec::new());
            crate::euler::contract::link_defects(self, &hes, &vs)
        } else {
            Vec::new()
        };
        let result = (|| {
            // Validate parameter range.
            if t <= 0.0 || t >= 1.0 {
                return Err(CoreError::PreconditionFailed(format!(
                    "split parameter t={t} must be in (0, 1)"
                )));
            }

            // Look up the edge.
            let edge_data = self
                .edges
                .get(edge)
                .ok_or_else(|| CoreError::InvalidHandle("edge handle is invalid".into()))?;

            let he_ab = edge_data.half_edge;
            let curve_on_edge = edge_data.curve.clone();

            // Get both half-edges.
            let he_ab_data = self
                .half_edges
                .get(he_ab)
                .ok_or_else(|| CoreError::InvalidHandle("half_edge on edge is invalid".into()))?;

            let vertex_a = he_ab_data.origin;
            let he_ab_next = he_ab_data.next;
            let he_ab_loop = he_ab_data.loop_;
            let pcurve_ab = he_ab_data.pcurve.clone();

            // Boundary edges have a null twin — handle them with a
            // simplified split that only touches the surviving side.
            let is_boundary = self.is_free_edge(edge);
            if is_boundary {
                return self.split_boundary_edge(
                    edge,
                    t,
                    he_ab,
                    vertex_a,
                    he_ab_next,
                    he_ab_loop,
                    &pcurve_ab,
                    &curve_on_edge,
                );
            }

            let he_ba = self.require_mate(he_ab)?;
            let he_ba_data = self
                .half_edges
                .get(he_ba)
                .ok_or_else(|| CoreError::InvalidHandle("twin half_edge is invalid".into()))?;

            let vertex_b = he_ba_data.origin;
            let he_ba_prev = he_ba_data.prev;
            let he_ba_loop = he_ba_data.loop_;
            let pcurve_ba = he_ba_data.pcurve.clone();

            // Compute the position of the new vertex.
            let pos_a = self.vertices[vertex_a].position;
            let pos_b = self.vertices[vertex_b].position;

            // `t` runs the half-edge's way (0 at `vertex_a`); the curve may
            // be authored the other way (boolean outputs), and `t` is
            // flipped before sampling, or `split_pos` lands at the wrong end.
            let curve_aligned = curve_on_edge
                .as_ref()
                .is_none_or(|c| split_position::curve_runs_first_fin(self, he_ab, c));
            let (split_pos, edge_a_curve_replacement, edge_b_curve) =
                split_position::split_position_and_propagation(
                    self,
                    &curve_on_edge,
                    he_ab,
                    he_ba,
                    curve_aligned,
                    (pos_a, pos_b),
                    t,
                );

            // New vertex V on the parent tolerant edge's curve: its ball is
            // the parent's tube, as both halves' (contract item 1).
            let parent_tolerance = self.edges[edge].tolerance;
            let vertex_v = self.vertices.insert(Vertex {
                position: split_pos,
                outgoing: Default::default(),
                name: None,
                tolerance: parent_tolerance,
            });

            // Split pcurves for he_ab (A->B direction) and he_ba (B->A direction).
            // For he_ab: split at parameter t → left goes to he_ab [A->V], right to he_vb [V->B].
            // For he_ba: split at (1-t) → left goes to he_bv [B->V], right to he_ba [V->A].
            let surface_of =
                |he: HalfEdgeHandle| -> Option<crate::geometry::surface::SurfaceGeometry> {
                    let loop_ = self.half_edges.get(he)?.loop_;
                    let face = self.loops.get(loop_)?.face;
                    self.faces
                        .get(face)?
                        .surface
                        .as_ref()
                        .map(|s| s.geometry.clone())
                };
            let (surface_ab, surface_ba) = (surface_of(he_ab), surface_of(he_ba));
            let linear = Tolerance::default().linear();
            let (pcurve_ab_left, pcurve_ab_right) = super::split_helpers::split_pcurve_at_point(
                &pcurve_ab,
                t,
                surface_ab.as_ref(),
                &split_pos,
                linear,
            );
            let (pcurve_ba_left, pcurve_ba_right) = super::split_helpers::split_pcurve_at_point(
                &pcurve_ba,
                1.0 - t,
                surface_ba.as_ref(),
                &split_pos,
                linear,
            );

            // Create the new edge (edge_b), inheriting the V→B portion
            // of the parent's curve when present (β-1-A).
            let edge_b = self.insert_edge_tracked(Edge {
                half_edge: Default::default(),
                curve: edge_b_curve,
                name: None,
                tolerance: parent_tolerance,
                canonical: Default::default(),
                role: Default::default(),
            });

            // Create new half-edges: he_vb (V->B) and he_bv (B->V).
            self.split_from(edge_b, edge);

            let he_vb = self.half_edges.insert(HalfEdge {
                origin: vertex_v,
                ring: RadialLinks::alone(),
                next: he_ab_next,
                prev: he_ab,
                edge: edge_b,
                loop_: he_ab_loop,
                pcurve: pcurve_ab_right,
            });

            let he_bv = self.half_edges.insert(HalfEdge {
                origin: vertex_b,
                ring: RadialLinks::pair(he_vb),
                next: he_ba,
                prev: he_ba_prev,
                edge: edge_b,
                loop_: he_ba_loop,
                pcurve: pcurve_ba_left,
            });

            // Patch twin of he_vb.
            self.half_edges.at(he_vb).set_mate(he_bv);

            if he_ab_next == he_ba {
                // SEAM TURNAROUND at B (he_ab and its twin are adjacent in
                // one loop — a cone apex seam, or a bigon seam loop). The
                // generic four rewires alias here (he_ab_next == he_ba and
                // he_ba_prev == he_ab) and orphan he_vb from the cycle
                // (measured: the cone-apex seam split left mef's loop walk
                // spinning). Desired chain:
                // he_ab (A→V) → he_vb (V→B) → he_bv (B→V) → he_ba (V→A).
                self.half_edges.at(he_ab).next = he_vb;
                self.half_edges.at(he_vb).prev = he_ab;
                self.half_edges.at(he_vb).next = he_bv;
                self.half_edges.at(he_bv).prev = he_vb;
                self.half_edges.at(he_bv).next = he_ba;
                self.half_edges.at(he_ba).prev = he_bv;
            } else {
                // Rewire the chain on he_ab's side:
                // he_ab -> he_vb -> he_ab_next  (was: he_ab -> he_ab_next)
                self.half_edges.at(he_ab).next = he_vb;
                self.half_edges.at(he_ab_next).prev = he_vb;

                // Rewire the chain on he_ba's side:
                // he_ba_prev -> he_bv -> he_ba  (was: he_ba_prev -> he_ba)
                self.half_edges.at(he_ba_prev).next = he_bv;
                self.half_edges.at(he_ba).prev = he_bv;
            }

            // Update he_ba origin: was B, now V (since the original edge A->B
            // becomes A->V, its twin goes V->A).
            self.set_fin_origin(he_ba, vertex_v);

            // Assign split pcurves to the original half-edges.
            self.set_fin_pcurve(he_ab, pcurve_ab_left);
            self.set_fin_pcurve(he_ba, pcurve_ba_right);

            // Update edge_b to point to he_vb.
            self.edges.at(edge_b).half_edge = he_vb;

            // β-1-A: shorten the original edge's curve to its A→V
            // portion (a no-op when the parent had no curve).
            self.set_edge_curve(edge, edge_a_curve_replacement);

            // Update vertex outgoing pointers.
            self.vertices.at(vertex_v).outgoing = he_vb;

            // If B's outgoing was he_ba (which now originates at V), update it to he_bv.
            if self.vertices[vertex_b].outgoing == he_ba {
                self.vertices.at(vertex_b).outgoing = he_bv;
            }

            // Split curve geometry if present (routing lives in
            // `split_position::route_split_curves` — direction decision and
            // half-to-edge assignment must agree with `split_pos` above).
            split_position::route_split_curves(
                self,
                &curve_on_edge,
                he_ab,
                he_ba,
                curve_aligned,
                &pcurve_ab,
                &pcurve_ba,
                edge,
                edge_b,
                pos_a,
                pos_b,
                split_pos,
                t,
            );

            Ok(SplitEdgeResult {
                vertex: vertex_v,
                edge_a: edge,
                edge_b,
            })
        })();
        if let Ok(r) = &result {
            crate::euler::contract::assert_links(
                self,
                crate::error::TopologyOperation::SplitEdge,
                &before,
                &[self.edge_fins(r.edge_a), self.edge_fins(r.edge_b)].concat(),
                &[r.vertex],
            );
        }
        result
    }
}

pub(crate) use super::split_helpers::split_pcurve_at;

#[cfg(test)]
#[path = "split_tests.rs"]
mod tests;
