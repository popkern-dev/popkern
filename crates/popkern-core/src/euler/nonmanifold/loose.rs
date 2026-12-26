//! What a construction leaves over, taken away: a side of an edge no loop
//! has, an edge with neither side on one, a vertex nothing meets.
//!
//! A builder makes each edge with its two sides and gives them to loops. A
//! side left over at the boundary of a sheet goes, and the edge is free
//! ([`BRep::open_edge_side`]); an edge nobody needed goes whole
//! ([`BRep::drop_loose_edge`]), and so do the vertices only it had
//! ([`BRep::drop_loose_vertices`]).

use super::EulerError;
use crate::answer::Answer;
use crate::geometry::curve::CurveEval;
use crate::geometry::surface::SurfaceEval;
use crate::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle};

impl BRep {
    /// Take away `side`, a side of an edge that no loop has: the edge is a
    /// free one, the boundary of a sheet, held by its other side, with its
    /// curve run that side's way. Counts: fins −1.
    ///
    /// # Errors
    ///
    /// [`EulerError::SideInUse`] when a loop has `side`, or it is not one
    /// of two with a loop on the other; the body is unchanged.
    pub fn open_edge_side(&mut self, side: HalfEdgeHandle) -> Result<(), EulerError> {
        let decline = Err(EulerError::SideInUse { side });
        let on_loop = |h: HalfEdgeHandle| {
            let d = self.half_edges.get(h)?;
            Some(self.loops.contains_key(d.loop_))
        };
        let Some(data) = self.half_edges.get(side) else {
            return decline;
        };
        let (edge, mate) = (data.edge, data.mate());
        let Some(kept) = mate.filter(|&m| m != side && on_loop(m) == Some(true)) else {
            return decline;
        };
        if on_loop(side) != Some(false) {
            return decline;
        }
        // Read before the side goes: a closed edge without a pcurve yet
        // runs its curve by its first side.
        let along = self.runs_curve(kept);
        self.remove_half_edge_reanchored(side);
        self.half_edges.at(kept).clear_mate();
        self.edges.at(edge).half_edge = kept;
        if !along && let Some(curve) = self.edge_mut(edge).and_then(|e| e.curve.as_mut()) {
            std::mem::swap(&mut curve.t_start, &mut curve.t_end);
        }
        Ok(())
    }

    /// Whether `h` runs its edge's curve: an open edge by its ends, a closed
    /// one by the way `h`'s pcurve leaves the vertex or, without one, by the
    /// convention that its first side does.
    fn runs_curve(&self, h: HalfEdgeHandle) -> bool {
        let he = &self.half_edges[h];
        if self.fin_end(h) != Some(he.origin) {
            self.fin_along_curve(h).and_then(Answer::known)
        } else {
            self.closed_pcurve_runs_curve(h)
        }
        .unwrap_or_else(|| self.edges[he.edge].half_edge == h)
    }

    /// Whether the pcurve of `h`, on a closed edge, leaves the vertex the
    /// way the edge's curve does. `None` without a pcurve or a surface.
    fn closed_pcurve_runs_curve(&self, h: HalfEdgeHandle) -> Option<bool> {
        let he = self.half_edges.get(h)?;
        let curve = self.edges.get(he.edge)?.curve.as_ref()?;
        let pcurve = he.pcurve.as_ref()?;
        let face = self.loops.get(he.loop_)?.face;
        let surface = &self.faces.get(face)?.surface.as_ref()?.geometry;
        let image = |t: f64| {
            let q = pcurve.point_at(t);
            surface.point_at(q.x, q.y)
        };
        let step = 1e-3;
        let along =
            image(pcurve.t_start + step * (pcurve.t_end - pcurve.t_start)) - image(pcurve.t_start);
        let ahead = curve
            .geometry
            .point_at(curve.t_start + step * (curve.t_end - curve.t_start))
            - curve.geometry.point_at(curve.t_start);
        Some(along.dot(&ahead) >= 0.0)
    }

    /// Remove `edge`, neither side of which any loop has, with its sides.
    /// Counts: edges −1, fins −2.
    ///
    /// # Errors
    ///
    /// [`EulerError::SideInUse`] when a loop has a side of it, or a shell
    /// holds it as a wire; the body is unchanged.
    pub fn drop_loose_edge(&mut self, edge: EdgeHandle) -> Result<(), EulerError> {
        // Through the mate: a ring walk passes over sides on no loop.
        let first = self.edges.get(edge).map(|e| e.half_edge);
        let fins: Vec<HalfEdgeHandle> = first
            .into_iter()
            .chain(first.and_then(|h| self.mate(h)))
            .filter(|&h| self.half_edges.contains_key(h))
            .collect();
        let held = self.shells.values().any(|s| s.wire_edges.contains(&edge));
        let used = fins
            .iter()
            .copied()
            .find(|&h| held || self.loops.contains_key(self.half_edges[h].loop_));
        if let Some(side) = used {
            return Err(EulerError::SideInUse { side });
        }
        for h in fins {
            self.remove_half_edge_reanchored(h);
        }
        self.edges.remove(edge);
        self.repoint_stale_outgoing();
        Ok(())
    }

    /// Remove every vertex nothing meets: no fin leaves it, no loop names it
    /// and no shell holds it. Returns how many went.
    pub fn drop_loose_vertices(&mut self) -> usize {
        self.repoint_stale_outgoing();
        let alone: Vec<_> = self
            .vertices
            .iter()
            .filter(|(_, d)| !self.half_edges.contains_key(d.outgoing))
            .map(|(v, _)| v)
            .filter(|&v| self.vertex_uses(v).is_empty())
            .collect();
        for &v in &alone {
            self.vertices.remove(v);
        }
        alone.len()
    }

    /// Make `ring`, a hole of `face`, its outer loop, and the outer loop a
    /// hole: which one is outer is what the caller read off the geometry.
    ///
    /// # Errors
    ///
    /// [`EulerError::NotJoinable`] when `ring` is no hole of `face`.
    pub fn make_loop_outer(
        &mut self,
        face: FaceHandle,
        ring: LoopHandle,
    ) -> Result<(), EulerError> {
        let held = self
            .faces
            .get(face)
            .is_some_and(|f| f.inner_loops.contains(&ring));
        if !held {
            return Err(EulerError::NotJoinable {
                face,
                reason: "the loop is no hole of the face".into(),
            });
        }
        let data = self.faces.at(face);
        let was = std::mem::replace(&mut data.outer_loop, ring);
        data.inner_loops.retain(|&l| l != ring);
        data.inner_loops.push(was);
        Ok(())
    }
}

#[cfg(test)]
#[path = "loose_tests.rs"]
mod tests;
