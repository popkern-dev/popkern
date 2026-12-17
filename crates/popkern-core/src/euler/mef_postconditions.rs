//! Postconditions of `mef` and `kef`: counts and the operators' own links.

use crate::error::CoreError;
use crate::euler::contract::{EulerDelta, EulerTopologyCounts};
use crate::euler::mef::{KefResult, MefResult};
use crate::topology::{BRep, HalfEdgeHandle, LoopHandle};

impl BRep {
    pub(super) fn verify_mef_postconditions(
        &self,
        before: EulerTopologyCounts,
        result: MefResult,
        old_loop: LoopHandle,
    ) -> Result<(), CoreError> {
        EulerDelta::verify(
            crate::error::TopologyOperation::Mef,
            before,
            EulerTopologyCounts::from_brep(self),
            EulerDelta::mef(),
        )?;
        let edge = self
            .edges
            .get(result.edge)
            .ok_or_else(|| CoreError::PreconditionFailed("mef edge is not live".into()))?;
        if edge.half_edge != result.half_edge {
            return Err(CoreError::PreconditionFailed(
                "mef edge does not reference the created half-edge".into(),
            ));
        }
        let half_edge = self
            .half_edges
            .get(result.half_edge)
            .ok_or_else(|| CoreError::PreconditionFailed("mef half-edge is not live".into()))?;
        let twin = self.half_edges.get(result.half_edge_twin).ok_or_else(|| {
            CoreError::PreconditionFailed("mef twin half-edge is not live".into())
        })?;
        if half_edge.mate() != Some(result.half_edge_twin)
            || twin.mate() != Some(result.half_edge)
            || half_edge.edge != result.edge
            || twin.edge != result.edge
            || half_edge.loop_ != old_loop
            || twin.loop_ != result.loop_
        {
            return Err(CoreError::PreconditionFailed(
                "mef created half-edge pair is not consistently wired".into(),
            ));
        }
        let new_face = self
            .faces
            .get(result.face)
            .ok_or_else(|| CoreError::PreconditionFailed("mef face is not live".into()))?;
        if new_face.outer_loop != result.loop_ {
            return Err(CoreError::PreconditionFailed(
                "mef face does not own the created loop".into(),
            ));
        }
        if self
            .loops
            .get(result.loop_)
            .is_none_or(|loop_data| loop_data.face != result.face)
        {
            return Err(CoreError::PreconditionFailed(
                "mef loop does not point to the created face".into(),
            ));
        }
        self.verify_mef_loop_contains(old_loop, &[result.half_edge])?;
        self.verify_mef_loop_contains(result.loop_, &[result.half_edge_twin])?;
        self.validate_manifold_edges().map_err(CoreError::from)
    }

    pub(super) fn verify_kef_postconditions(
        &self,
        before: EulerTopologyCounts,
        result: KefResult,
    ) -> Result<(), CoreError> {
        EulerDelta::verify(
            crate::error::TopologyOperation::Kef,
            before,
            EulerTopologyCounts::from_brep(self),
            EulerDelta::kef(),
        )?;
        if self.edges.contains_key(result.removed_edge)
            || self.faces.contains_key(result.removed_face)
            || self.loops.contains_key(result.removed_loop)
            || self.half_edges.contains_key(result.removed_half_edge)
            || self.half_edges.contains_key(result.removed_half_edge_twin)
        {
            return Err(CoreError::PreconditionFailed(
                "kef left removed topology live".into(),
            ));
        }
        for face in self.faces.values() {
            if face.outer_loop == result.removed_loop
                || face.inner_loops.contains(&result.removed_loop)
            {
                return Err(CoreError::PreconditionFailed(
                    "kef left a live face referencing removed loop".into(),
                ));
            }
        }
        for half_edge in self.half_edges.values() {
            if half_edge.edge == result.removed_edge
                || half_edge.loop_ == result.removed_loop
                || half_edge.next == result.removed_half_edge
                || half_edge.next == result.removed_half_edge_twin
                || half_edge.prev == result.removed_half_edge
                || half_edge.prev == result.removed_half_edge_twin
            {
                return Err(CoreError::PreconditionFailed(
                    "kef left live half-edge references to removed topology".into(),
                ));
            }
        }
        let loop_anchor = self
            .loops
            .get(result.surviving_loop)
            .ok_or_else(|| CoreError::PreconditionFailed("kef surviving loop is not live".into()))?
            .half_edge;
        self.verify_mef_loop_contains(result.surviving_loop, &[loop_anchor])?;
        self.validate_manifold_edges().map_err(CoreError::from)
    }

    pub(super) fn verify_mef_loop_contains(
        &self,
        loop_: LoopHandle,
        required: &[HalfEdgeHandle],
    ) -> Result<(), CoreError> {
        let start = self
            .loops
            .get(loop_)
            .ok_or_else(|| CoreError::PreconditionFailed("loop is not live".into()))?
            .half_edge;
        let mut cursor = start;
        let mut visited = std::collections::BTreeSet::new();
        for _ in 0..=self.half_edges.len() {
            let half_edge = self.half_edges.get(cursor).ok_or_else(|| {
                CoreError::PreconditionFailed("loop references a missing half-edge".into())
            })?;
            if half_edge.loop_ != loop_ {
                return Err(CoreError::PreconditionFailed(
                    "loop walk left the expected loop".into(),
                ));
            }
            if !visited.insert(cursor) {
                return Err(CoreError::PreconditionFailed(
                    "loop repeats before closing".into(),
                ));
            }
            cursor = half_edge.next;
            if cursor == start {
                if required.iter().all(|half_edge| visited.contains(half_edge)) {
                    return Ok(());
                }
                return Err(CoreError::PreconditionFailed(
                    "loop is missing required half-edge".into(),
                ));
            }
        }
        Err(CoreError::PreconditionFailed(
            "loop did not close during verification".into(),
        ))
    }
}
