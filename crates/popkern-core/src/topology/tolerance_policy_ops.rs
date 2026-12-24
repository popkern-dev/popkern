//! The tolerance policy's entry points for single entities and whole
//! bodies (split from `tolerance_policy.rs` under the line budget): a
//! repair's moved vertex, a similarity's scale, a carried operand edge,
//! a coarser operand's defaults made explicit, and the direct setters
//! kept for tests and callers holding a value the measure cannot see.

use super::brep::BRep;
use super::tolerance_policy::Touched;
use crate::precision::EntityHandle;
use crate::tolerance::Tolerance;
use crate::topology::{EdgeHandle, VertexHandle};

impl BRep {
    /// Set an entity's tolerance directly — debug-asserts value >= current
    /// (monotonicity). For tests and callers holding a value the measure
    /// cannot see; producers report facts to [`Self::settle_tolerances`].
    pub fn set_entity_tolerance(&mut self, handle: EntityHandle, value: f64) {
        match handle {
            EntityHandle::Vertex(vh) => {
                debug_assert!(value >= self.vertex_tolerance(vh), "monotonicity");
                self.vertices.at(vh).tolerance = Some(value);
            }
            EntityHandle::Edge(eh) => {
                debug_assert!(value >= self.edge_tolerance(eh), "monotonicity");
                self.edges.at(eh).tolerance = Some(value);
            }
            EntityHandle::Face(fh) => {
                debug_assert!(value >= self.face_tolerance(fh), "monotonicity");
                self.faces.at(fh).tolerance = Some(value);
            }
        }
    }

    /// Intentionally tighten tolerance after recovery (only code path that reduces).
    pub fn recover_entity_tolerance(&mut self, handle: EntityHandle, value: f64) {
        match handle {
            EntityHandle::Vertex(vh) => self.vertices.at(vh).tolerance = Some(value),
            EntityHandle::Edge(eh) => self.edges.at(eh).tolerance = Some(value),
            EntityHandle::Face(fh) => self.faces.at(fh).tolerance = Some(value),
        }
    }

    /// Re-measure edge `eh` as if rebuilt: its stamp becomes its measured
    /// inconsistency (it may shrink), its vertices re-settle. Returns
    /// the edge's tolerance after.
    ///
    /// # Errors
    ///
    /// [`crate::error::CoreError::InvalidHandle`] for an unknown edge.
    pub fn recover_edge_consistency(
        &mut self,
        eh: EdgeHandle,
    ) -> Result<f64, crate::error::CoreError> {
        if !self.edges.contains_key(eh) {
            return Err(crate::error::CoreError::InvalidHandle(format!(
                "EdgeHandle {eh:?}"
            )));
        }
        let touched = Touched {
            rebuilt: [eh].into_iter().collect(),
            ..Touched::default()
        };
        self.settle_tolerances(&touched);
        Ok(self.edge_tolerance(eh))
    }

    /// Re-measure vertex `vh` from its edges: its stamp becomes the
    /// largest end gap plus tube over its fins (it may shrink). Returns
    /// the vertex's tolerance after.
    ///
    /// # Errors
    ///
    /// [`crate::error::CoreError::InvalidHandle`] for an unknown vertex.
    pub fn recover_vertex_precision(
        &mut self,
        vh: VertexHandle,
    ) -> Result<f64, crate::error::CoreError> {
        if !self.vertices.contains_key(vh) {
            return Err(crate::error::CoreError::InvalidHandle(format!(
                "VertexHandle {vh:?}"
            )));
        }
        self.vertices.at(vh).tolerance = None;
        self.settle_vertex(vh, 0.0);
        Ok(self.vertex_tolerance(vh))
    }

    /// Move vertex `v` to `target` by a repair that moved it `motion`:
    /// its ball holds where it was and its edges' ends and tubes where it
    /// is (tolerance policy), and the body's imprecision ceiling admits
    /// the motion.
    pub fn move_vertex_settled(
        &mut self,
        v: VertexHandle,
        target: crate::geometry::Point3,
        motion: f64,
    ) {
        let Some(vertex) = self.vertex_mut(v) else {
            return;
        };
        vertex.position = target;
        self.settle_vertex(v, motion);
        if motion > self.max_imprecision {
            self.max_imprecision =
                (motion * 1.01).max(motion + Tolerance::default().numerical_floor());
        }
    }

    /// Under a similarity of ratio `scale`, every inconsistency scales
    /// with the body (contract item 8): explicit vertex and edge stamps
    /// and the imprecision ceiling scale by `scale`; a stamp falling
    /// within the reach of the (unscaled) model tolerance returns to the
    /// default, and the ceiling never drops below a hundred times the
    /// model tolerance (its default). The model tolerance itself is the
    /// caller's to choose.
    pub fn scale_tolerances(&mut self, scale: f64) {
        let scale = scale.abs();
        if !scale.is_finite() || scale == 0.0 || (scale - 1.0).abs() <= 1e-12 {
            return;
        }
        let reach = Tolerance::default().linear_reach();
        let at = |t: Option<f64>| t.map(|t| t * scale).filter(|&t| t > reach);
        for v in self.vertices.values_mut() {
            v.tolerance = at(v.tolerance);
        }
        for e in self.edges.values_mut() {
            e.tolerance = at(e.tolerance);
        }
        self.max_imprecision =
            (self.max_imprecision * scale).max(100.0 * Tolerance::default().linear());
    }

    /// Stamps within the reach of the model tolerance read as the
    /// default (after the model tolerance changed).
    pub fn drop_default_stamps(&mut self) {
        let reach = Tolerance::default().linear_reach();
        for v in self.vertices.values_mut() {
            v.tolerance = v.tolerance.filter(|&t| t > reach);
        }
        for e in self.edges.values_mut() {
            e.tolerance = e.tolerance.filter(|&t| t > reach);
        }
    }

    /// A piece of an operand's edge keeps the tolerance its source was
    /// built to (an edge split or carried whole is the same tolerant
    /// edge), never lowering what the piece already records; its end
    /// vertices grow to hold it.
    pub fn carry_edge_tolerance(&mut self, e: EdgeHandle, source: f64) {
        if let Some(edge) = self.edges.get_mut(e)
            && source > edge.tolerance.unwrap_or(0.0)
            && source > Tolerance::default().linear_reach()
        {
            edge.tolerance = Some(source);
            // Its ends' balls hold the carried tube (contract item 1):
            // a piece's new vertex would otherwise read the default.
            let ends: Vec<VertexHandle> = self
                .edge_fins(e)
                .into_iter()
                .flat_map(|h| [Some(self.half_edges[h].origin), self.fin_destination(h)])
                .flatten()
                .collect();
            for v in ends {
                if self.vertex_tolerance(v) < source {
                    self.settle_vertex(v, source);
                }
            }
        }
    }

    /// A body read back with its own (retired) resolution `own`: when
    /// it is coarser than the kernel's, every vertex and edge reading the
    /// default (`None`) records `own` explicitly (faces carry no
    /// tolerance in the contract), so its effective tolerance is
    /// unchanged now that the default is the kernel's. A value at or
    /// finer than the kernel's changes nothing. Returns how many
    /// entities were made explicit.
    pub fn stamp_defaults_at(&mut self, own: f64) -> usize {
        if own <= crate::resolution::linear() {
            return 0;
        }
        let mut made = 0;
        for v in self.vertices.values_mut().filter(|v| v.tolerance.is_none()) {
            v.tolerance = Some(own);
            made += 1;
        }
        for e in self.edges.values_mut().filter(|e| e.tolerance.is_none()) {
            e.tolerance = Some(own);
            made += 1;
        }
        made
    }

    /// Settle every vertex an edge's tolerance exceeds: a producer that
    /// carried or measured edge stamps without settling their ends (a
    /// boolean's assembly carrying an operand edge's tolerance to its
    /// pieces) leaves the vertices' balls holding the tubes (contract
    /// item 1). Returns the vertices stamped.
    pub fn settle_vertices_under_their_edges(&mut self) -> usize {
        let mut touched = Touched::default();
        for (e, edge) in &self.edges {
            if edge.tolerance.is_none() {
                continue;
            }
            let t_e = self.edge_tolerance(e);
            // Ends read off the fins: a free edge (a lone fin) has no
            // mate to name its far vertex.
            for h in self.edge_fins(e) {
                let ends = [Some(self.half_edges[h].origin), self.fin_destination(h)];
                for v in ends.into_iter().flatten() {
                    if self.vertex_tolerance(v) < t_e {
                        touched.vertices.insert(v);
                    }
                }
            }
        }
        if touched.is_empty() {
            return 0;
        }
        self.settle_tolerances(&touched).vertices_stamped
    }
}

impl Touched {
    /// What changed in `brep` since `mark`, read from the edit journal
    /// (PK-1394): the edges whose consistency may have changed and the
    /// vertices moved or created, so a producer editing a body in place
    /// reports its edits by construction. Producer facts (floors, gap
    /// allowances, the growth bound, what a stamp past the ceiling becomes)
    /// are added by the caller.
    pub fn since(brep: &BRep, mark: &super::edit_journal::JournalMark) -> Self {
        let changes = brep.changes_since(mark);
        let edges = changes.edges(brep);
        let vertices = changes
            .moved_vertices
            .iter()
            .chain(&changes.new_vertices)
            .copied()
            .collect();
        Self {
            edges,
            vertices,
            ..Self::default()
        }
    }
}
