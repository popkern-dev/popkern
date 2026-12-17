//! Postconditions of `mev` and `kev`: counts and the operators' own links.

use crate::error::CoreError;
use crate::euler::contract::{EulerDelta, EulerTopologyCounts, verify_loop_contains_half_edges};
use crate::euler::mev::{KevResult, MevResult};
use crate::topology::{BRep, LoopHandle};

impl BRep {
    pub(super) fn verify_mev_postconditions(
        &self,
        op: crate::error::TopologyOperation,
        before: EulerTopologyCounts,
        result: MevResult,
        expected_loop: LoopHandle,
    ) -> Result<(), CoreError> {
        EulerDelta::verify(
            op,
            before,
            EulerTopologyCounts::from_brep(self),
            EulerDelta::mev(),
        )?;
        let edge = self
            .edges
            .get(result.edge)
            .ok_or_else(|| CoreError::PreconditionFailed("mev edge is not live".into()))?;
        if edge.half_edge != result.half_edge {
            return Err(CoreError::PreconditionFailed(
                "mev edge does not reference the created half-edge".into(),
            ));
        }
        let half_edge = self
            .half_edges
            .get(result.half_edge)
            .ok_or_else(|| CoreError::PreconditionFailed("mev half-edge is not live".into()))?;
        let twin = self.half_edges.get(result.half_edge_twin).ok_or_else(|| {
            CoreError::PreconditionFailed("mev twin half-edge is not live".into())
        })?;
        if half_edge.mate() != Some(result.half_edge_twin)
            || twin.mate() != Some(result.half_edge)
            || half_edge.edge != result.edge
            || twin.edge != result.edge
            || half_edge.loop_ != expected_loop
            || twin.loop_ != expected_loop
        {
            return Err(CoreError::PreconditionFailed(
                "mev created half-edge pair is not consistently wired".into(),
            ));
        }
        let vertex = self.vertices.get(result.vertex).ok_or_else(|| {
            CoreError::PreconditionFailed("mev created vertex is not live".into())
        })?;
        if vertex.outgoing != result.half_edge_twin || twin.origin != result.vertex {
            return Err(CoreError::PreconditionFailed(
                "mev created vertex does not own the created twin half-edge".into(),
            ));
        }
        verify_loop_contains_half_edges(
            self,
            expected_loop,
            &[result.half_edge, result.half_edge_twin],
        )?;
        self.validate_manifold_edges().map_err(CoreError::from)
    }

    pub(super) fn verify_kev_postconditions(
        &self,
        before: EulerTopologyCounts,
        result: KevResult,
    ) -> Result<(), CoreError> {
        EulerDelta::verify(
            crate::error::TopologyOperation::Kev,
            before,
            EulerTopologyCounts::from_brep(self),
            EulerDelta::kev(),
        )?;
        if self.vertices.contains_key(result.vertex)
            || self.edges.contains_key(result.edge)
            || self.half_edges.contains_key(result.half_edge)
            || self.half_edges.contains_key(result.half_edge_twin)
        {
            return Err(CoreError::PreconditionFailed(
                "kev left removed topology live".into(),
            ));
        }
        if self.is_free_edge(result.edge) {
            return Err(CoreError::PreconditionFailed(
                "kev left removed edge in boundary set".into(),
            ));
        }
        for edge in self.edges.values() {
            if edge.half_edge == result.half_edge || edge.half_edge == result.half_edge_twin {
                return Err(CoreError::PreconditionFailed(
                    "kev left a live edge referencing removed half-edges".into(),
                ));
            }
        }
        for half_edge in self.half_edges.values() {
            let stale_reference = if half_edge.edge == result.edge {
                Some("edge")
            } else if half_edge.mate() == Some(result.half_edge)
                || half_edge.mate() == Some(result.half_edge_twin)
            {
                Some("twin")
            } else if half_edge.next == result.half_edge || half_edge.next == result.half_edge_twin
            {
                Some("next")
            } else if half_edge.prev == result.half_edge || half_edge.prev == result.half_edge_twin
            {
                Some("prev")
            } else if half_edge.origin == result.vertex {
                Some("origin")
            } else {
                None
            };
            if let Some(field) = stale_reference {
                return Err(CoreError::PreconditionFailed(format!(
                    "kev left live half-edge {field} reference to removed topology"
                )));
            }
        }
        let loop_anchor = self
            .loops
            .get(result.loop_)
            .ok_or_else(|| CoreError::PreconditionFailed("kev loop is not live".into()))?
            .half_edge;
        if self.half_edges.contains_key(loop_anchor) {
            verify_loop_contains_half_edges(self, result.loop_, &[loop_anchor])?;
        }
        self.validate_manifold_edges().map_err(CoreError::from)
    }
}
