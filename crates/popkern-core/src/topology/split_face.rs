//! Splitting a face along a trim curve between two of its outer loop's vertices.

use super::split_helpers::reverse_nurbs_curve;
use crate::error::CoreError;
use crate::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge};
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::tolerance::Tolerance;
use crate::topology::{split_helpers::chart_branch_occurrences, *};

impl BRep {
    ///
    /// The trim curve endpoints must lie at existing vertices on the face's
    /// boundary (created by prior `split_edge` calls if needed). This method
    /// finds the entry and exit vertices, calls `mef` to split the topology,
    /// then attaches the trim curve geometry to the new edge.
    ///
    /// Both resulting faces retain the original face's surface geometry.
    ///
    /// # Errors
    ///
    /// - [`CoreError::InvalidHandle`] if the face handle is invalid.
    /// - [`CoreError::PreconditionFailed`] if the trim curve endpoints cannot
    ///   be matched to vertices on the face's outer loop within tolerance.
    pub fn split_face(
        &mut self,
        face: FaceHandle,
        trim_curve_uv: &NurbsCurve,
        trim_curve_3d: &NurbsCurve,
        tolerance: &Tolerance,
    ) -> Result<SplitFaceResult, CoreError> {
        // The operator's links checked in its neighbourhood (FD2 S5).
        #[allow(clippy::redundant_closure_call)]
        // The defects already in its neighbourhood, read with its
        // arguments (checking builds only).
        let before = if crate::euler::contract::CHECKING {
            let (hes, vs): (
                Vec<crate::topology::HalfEdgeHandle>,
                Vec<crate::topology::VertexHandle>,
            ) = (
                crate::euler::contract::loop_seeds(
                    self,
                    &crate::euler::contract::face_loops(self, face),
                ),
                Vec::new(),
            );
            crate::euler::contract::link_defects(self, &hes, &vs)
        } else {
            Vec::new()
        };
        let result = (|| {
            // Validate face handle.
            let face_data = self
                .faces
                .get(face)
                .ok_or_else(|| CoreError::InvalidHandle("face handle is invalid".into()))?;

            let outer_loop = face_data.outer_loop;

            // Get the trim curve start and end points in 3D.
            let (t_start, t_end) = trim_curve_3d.parameter_range();
            let curve_start = trim_curve_3d.point_at(t_start);
            let curve_end = trim_curve_3d.point_at(t_end);

            // Walk the outer loop to find half-edges whose origin vertices
            // match the curve start and end points.
            let loop_start_he = self
                .loops
                .get(outer_loop)
                .ok_or_else(|| CoreError::InvalidHandle("outer loop handle is invalid".into()))?
                .half_edge;

            let mut he_entry: Option<HalfEdgeHandle> = None;
            let mut he_exit: Option<HalfEdgeHandle> = None;

            let mut cursor = loop_start_he;
            let max_iters = self.half_edges.len() + 1;
            let mut iters = 0;
            loop {
                let he_data = self.half_edges.get(cursor).ok_or_else(|| {
                    CoreError::InvalidHandle("half_edge in loop walk is invalid".into())
                })?;
                let vertex_pos = self.vertices[he_data.origin].position;

                if he_entry.is_none() && tolerance.points_coincident(&vertex_pos, &curve_start) {
                    he_entry = Some(cursor);
                } else if he_exit.is_none() && tolerance.points_coincident(&vertex_pos, &curve_end)
                {
                    he_exit = Some(cursor);
                }

                cursor = he_data.next;
                iters += 1;
                if cursor == loop_start_he || iters >= max_iters {
                    break;
                }
            }

            // If we found exit but not entry on first pass, or entry but
            // not exit, do a second pass checking the other direction
            // assignment. The curve endpoints may appear in either order
            // around the loop.
            if he_entry.is_some() && he_exit.is_none() {
                he_exit = super::split_helpers::find_loop_vertex_coincident(
                    self,
                    loop_start_he,
                    he_entry,
                    &curve_end,
                    tolerance,
                );
            } else if he_exit.is_some() && he_entry.is_none() {
                he_entry = super::split_helpers::find_loop_vertex_coincident(
                    self,
                    loop_start_he,
                    he_exit,
                    &curve_start,
                    tolerance,
                );
            }

            // NEAR-VERTEX rescue for endpoints the strict pass missed —
            // see `nearest_loop_vertex_within_band` for the trust model.
            if he_entry.is_none() {
                he_entry = self.nearest_loop_vertex_within_band(
                    loop_start_he,
                    &curve_start,
                    he_exit,
                    tolerance,
                );
            }
            if he_exit.is_none() {
                he_exit = self.nearest_loop_vertex_within_band(
                    loop_start_he,
                    &curve_end,
                    he_entry,
                    tolerance,
                );
            }

            // INNER-LOOP cut (hole-rim band split, PK-185/PK-186): both
            // endpoints can live on one HOLE loop — interior-rail spur
            // tips at reflex hole corners; see `match_inner_loop_cut`.
            // Only fires when the outer loop failed to supply both
            // endpoints — previously a guaranteed precondition error.
            if (he_entry.is_none() || he_exit.is_none())
                && let Some((entry, exit)) =
                    self.match_inner_loop_cut(face, &curve_start, &curve_end, tolerance)
            {
                he_entry = Some(entry);
                he_exit = Some(exit);
            }

            // Structured decline evidence: how far the endpoint actually
            // sits from the loop (a reader can classify the miss — fit
            // slop, amplified graze slide, or a genuinely absent vertex —
            // without re-running under a debugger).
            let nearest_miss = |target: &crate::geometry::Point3| -> f64 {
                let mut best = f64::INFINITY;
                let mut cursor = loop_start_he;
                for _ in 0..self.half_edges.len() + 1 {
                    let Some(he_data) = self.half_edges.get(cursor) else {
                        break;
                    };
                    if let Some(v) = self.vertices.get(he_data.origin) {
                        best = best.min(v.position.distance_to(target));
                    }
                    cursor = he_data.next;
                    if cursor == loop_start_he {
                        break;
                    }
                }
                best
            };
            let he_entry = he_entry.ok_or_else(|| {
                CoreError::PreconditionFailed(format!(
                    "trim curve start point ({:.6},{:.6},{:.6}) does not match any vertex on the \
                 face boundary (nearest loop vertex {:.3e} away)",
                    curve_start.x,
                    curve_start.y,
                    curve_start.z,
                    nearest_miss(&curve_start)
                ))
            })?;
            let he_exit = he_exit.ok_or_else(|| {
                CoreError::PreconditionFailed(format!(
                    "trim curve end point ({:.6},{:.6},{:.6}) does not match any vertex on the \
                 face boundary (nearest loop vertex {:.3e} away)",
                    curve_end.x,
                    curve_end.y,
                    curve_end.z,
                    nearest_miss(&curve_end)
                ))
            })?;

            let (he_entry, he_exit) =
                chart_branch_occurrences(self, he_entry, he_exit, trim_curve_uv);
            let original_surface = self.faces[face].surface.clone();

            let entry_at_start = tolerance.points_coincident(
                &self.vertices[self.half_edges[he_entry].origin].position,
                &curve_start,
            );
            if crate::trace::trace_enabled("face-split") {
                eprintln!("    [split-face] entry_at_start={entry_at_start}");
            }

            // Call mef to split the face topology. `mef` is purely
            // topological: the split face keeps every hole it had.
            let cut_loop = self.half_edges[he_entry].loop_;
            let had_holes = !self.faces[face].inner_loops.is_empty();
            let mef_result = self.mef(he_entry, he_exit)?;

            // Attach the trim curve geometry to the new edge, preserving analytic
            // line semantics when the trim is a straight span.
            let trim_geometry = CurveGeometry::Nurbs(trim_curve_3d.clone());
            let trim_geometry = trim_geometry
                .canonical_line_in_range((t_start, t_end), tolerance.linear_at_least(1.0e-9))
                .unwrap_or(trim_geometry);
            let edge_curve = Some(CurveOnEdge {
                geometry: trim_geometry,
                t_start,
                t_end,
            });
            self.set_edge_curve(mef_result.edge, edge_curve);

            // Assign pcurves to the new half-edges by each half-edge's OWN
            // traversal direction. mef's half_edge runs origin(he_entry) →
            // origin(he_exit) — usually the trim's forward direction, but
            // the inner-loop matcher may return the pair SWAPPED relative
            // to the trim's parameterization (the winding rule owns
            // entry/exit order — PK-185/PK-186). A forward pcurve on a
            // backwards half-edge makes the loop's traversal disagree with
            // its geometry (measured, PK-428: both keyed-bore cap trims
            // took the swapped branch, every wall×cap pairing in the merge
            // graph then claimed the SAME direction and minted duplicate
            // edges — 8 self-twinned faces, non-manifold serve).
            let (forward_he, backward_he) = if entry_at_start {
                (mef_result.half_edge, mef_result.half_edge_twin)
            } else {
                (mef_result.half_edge_twin, mef_result.half_edge)
            };
            self.set_fin_pcurve(forward_he, Some(trim_curve_uv.clone().into()));
            self.set_fin_pcurve(backward_he, Some(reverse_nurbs_curve(trim_curve_uv).into()));

            // Both faces should keep the original surface geometry.
            // The original face (containing he_entry's side) already has it.
            // The new face needs a copy.
            if let Some(ref surface) = original_surface {
                self.set_face_surface(face, Some(surface.clone()));
                self.set_face_surface(mef_result.face, Some(surface.clone()));
            }

            // Each remaining hole belongs to the side whose outer boundary
            // contains it. Left on the original handle, a hole rode along
            // whenever that handle became the thin piece: on a 24-fin
            // housing whose seam fin joins the wall's outer loop, the
            // fillet's consumed sliver kept the opposite fin's footprint
            // and the strip absorbed it (edges 110 off their face —
            // PK-730). The cut hole itself keeps its owner by construction.
            if had_holes {
                self.rehome_inner_loops_except(face, mef_result.face, &[cut_loop]);
            }

            // Determine which face is face_a (original) and face_b (new).
            // After mef, the old loop stays on the old face, and the new loop
            // is on the new face. The original face handle is still `face`.
            Ok(SplitFaceResult {
                face_a: face,
                face_b: mef_result.face,
                new_edges: vec![mef_result.edge],
            })
        })();
        if let Ok(r) = &result {
            crate::euler::contract::assert_links(
                self,
                crate::error::TopologyOperation::SplitFace,
                &before,
                &crate::euler::contract::loop_seeds(
                    self,
                    &[
                        crate::euler::contract::face_loops(self, r.face_a),
                        crate::euler::contract::face_loops(self, r.face_b),
                    ]
                    .concat(),
                ),
                &[],
            );
        }
        result
    }
}
