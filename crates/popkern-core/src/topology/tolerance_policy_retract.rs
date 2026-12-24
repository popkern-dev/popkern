//! A body's tolerant entities, and taking back what they no longer need
//! (FD3, `fixed-resolution.md` §4).
//!
//! An entity is tolerant when its stamp lies past the kernel's reach: the
//! only sloppiness a body holds. A stamp only grows as operations work on
//! it, so one left by an import or a repair outlives its cause; the
//! retraction measures each stamp again with the one measure and lowers
//! or drops it. It never raises one, and it changes no geometry.

use super::brep::BRep;
use super::tolerance_policy::{MEASUREMENT_MARGIN, Touched};
use crate::precision::EntityHandle;
use crate::tolerance::Tolerance;
use crate::topology::{EdgeHandle, VertexHandle};
use std::collections::BTreeSet;

/// An edge or vertex holding a tolerance of its own past the kernel's
/// reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TolerantEntity {
    /// The entity.
    pub entity: EntityHandle,
    /// Its stamp.
    pub stamp: f64,
    /// The stamp its geometry needs, never more than `stamp`: `None`
    /// when the kernel's resolution holds it. An entity that cannot be
    /// measured (a tolerant edge without a curve) needs all it has.
    pub needed: Option<f64>,
}

impl BRep {
    /// The edges, then the vertices, whose stamps lie past the kernel's
    /// reach, each with what its geometry needs of it (a vertex's need
    /// read with its edges at theirs). The body is not changed.
    pub fn tolerant_entities(&self) -> Vec<TolerantEntity> {
        let stamped = self.stamped_past_reach();
        if stamped.is_empty() {
            return Vec::new();
        }
        let mut retracted = self.clone();
        retracted.retract_tolerances();
        stamped
            .into_iter()
            .map(|(entity, stamp)| TolerantEntity {
                entity,
                stamp,
                needed: retracted.own_stamp(entity),
            })
            .collect()
    }

    /// Lower every stamp to what its geometry needs, dropping it where
    /// the kernel's resolution holds the entity. Edges first, then the
    /// vertices, whose balls hold their edges' tubes. Returns what
    /// changed, each with its old stamp and its new one as `needed`; a
    /// second call returns nothing.
    ///
    /// A tolerance a producer knew and the measure cannot see (a glued
    /// copy's distance) is taken back too: call it on a body whose
    /// geometry is final.
    pub fn retract_tolerances(&mut self) -> Vec<TolerantEntity> {
        let reach = Tolerance::default().linear_reach();
        let stamped = self.stamped_past_reach();
        for &(entity, stamp) in &stamped {
            if let EntityHandle::Edge(e) = entity
                && self.measurable(e)
            {
                let need = MEASUREMENT_MARGIN * self.edge_inconsistency(e);
                if need < stamp {
                    self.edges.at(e).tolerance = (need > reach).then_some(need);
                }
            }
        }
        for &(entity, stamp) in &stamped {
            if let EntityHandle::Vertex(v) = entity {
                self.vertices.at(v).tolerance = None;
                // An end gap the old ball held is held still, whatever the
                // body's ceiling.
                self.settle_tolerances(&Touched {
                    vertices: BTreeSet::from([v]),
                    gap_allowance: Some(stamp),
                    ..Touched::default()
                });
                if self.vertices[v].tolerance.is_some_and(|t| t > stamp) {
                    self.vertices.at(v).tolerance = Some(stamp);
                }
            }
        }
        stamped
            .into_iter()
            .map(|(entity, stamp)| TolerantEntity {
                entity,
                stamp,
                needed: self.own_stamp(entity),
            })
            .filter(|t| t.needed != Some(t.stamp))
            .collect()
    }

    /// Edges then vertices with a stamp past the reach, in handle order.
    fn stamped_past_reach(&self) -> Vec<(EntityHandle, f64)> {
        let reach = Tolerance::default().linear_reach();
        let past = |t: Option<f64>| t.filter(|&t| t > reach);
        let edges = self
            .edges
            .iter()
            .filter_map(|(h, e)| past(e.tolerance).map(|t| (EntityHandle::Edge(h), t)));
        let vertices = self
            .vertices
            .iter()
            .filter_map(|(h, v)| past(v.tolerance).map(|t| (EntityHandle::Vertex(h), t)));
        edges.chain(vertices).collect()
    }

    /// An entity's own stamp past the reach.
    fn own_stamp(&self, entity: EntityHandle) -> Option<f64> {
        let edge = |e: EdgeHandle| self.edges.get(e).and_then(|e| e.tolerance);
        let vertex = |v: VertexHandle| self.vertices.get(v).and_then(|v| v.tolerance);
        match entity {
            EntityHandle::Edge(e) => edge(e),
            EntityHandle::Vertex(v) => vertex(v),
            EntityHandle::Face(_) => None,
        }
        .filter(|&t| t > Tolerance::default().linear_reach())
    }

    /// Whether every fin of `e` can be measured against its face: an edge
    /// read in part could lose a stamp another fin needs. A wire edge, on
    /// no face, has nothing to stray from.
    fn measurable(&self, e: EdgeHandle) -> bool {
        self.edges.get(e).is_some_and(|edge| edge.curve.is_some())
            && self.edge_fins(e).into_iter().all(|h| {
                let on_face = self
                    .half_edges
                    .get(h)
                    .and_then(|f| self.loops.get(f.loop_))
                    .is_some_and(|l| self.faces.contains_key(l.face));
                !on_face
                    || self.fin_screen(h).is_some()
                    || self.fin_surface_deviation(h, 2).is_some()
            })
    }
}

#[cfg(test)]
#[path = "tolerance_policy_retract_tests.rs"]
mod tests;
