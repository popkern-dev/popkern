//! [`FeatureTree`] mutation methods for the parametric feature timeline.
//!
//! Extracted from `timeline.rs` to keep each source file under 500 lines.
//! All items here are part of the `crate::timeline` module.

use popkern_core::naming::OperationId;

use crate::FeatureTree;
use crate::error::HistoryError;
use crate::feature::Feature;
use crate::node::{BodyId, FeatureId, FeatureNode};
use crate::undo::TreeCommand;

use super::{infer_dependencies, register_feature_params, resolve_body};

impl FeatureTree {
    /// Append a new feature at the end of the timeline.
    ///
    /// The feature's dependencies are automatically inferred from its
    /// [`crate::naming::EntityName`] references.  A new [`OperationId`] is
    /// assigned from the tree's internal counter.
    ///
    /// Body assignment follows these rules:
    /// - A [`Feature::Sketch`] with no dependencies creates a new body.
    /// - All other features (and sketches placed on a face) inherit the body
    ///   of their first dependency.  If there are no dependencies, they fall
    ///   back to `BodyId(0)`.
    pub fn add_feature(&mut self, feature: Feature, label: &str) -> FeatureId {
        self.add_feature_on(feature, label, None)
    }

    /// [`Self::add_feature`] with the receiving body named explicitly.
    ///
    /// A feature that references no entity (`Transform`, `Thicken`,
    /// `OffsetSolid`, `Boolean`) has no dependency to derive its body
    /// from, and `resolve_body` fell back to the first body — a
    /// translate recorded on a tool body moved the base body instead
    /// (measured, PK-383). `body` wins for such features; a feature
    /// whose entity references pin it to a body keeps that body (the
    /// override must not contradict provenance), and a body-starting
    /// feature (base-plane sketch, raw body) still starts a new body.
    pub fn add_feature_on(
        &mut self,
        feature: Feature,
        label: &str,
        body: Option<BodyId>,
    ) -> FeatureId {
        let label = &self.mint_feature_label(&feature, label);
        let op_id = OperationId(self.next_op_id);
        self.next_op_id += 1;

        let depends_on = infer_dependencies(&feature, &self.op_index);

        let derived = resolve_body(
            &feature,
            &depends_on,
            &mut self.body_manager,
            &self.features,
        );
        let body = self.chosen_body(&feature, &depends_on, body, derived, true);

        let node = FeatureNode {
            feature,
            operation_id: op_id,
            label: label.to_string(),
            depends_on,
            suppressed: false,
            body,
            suppress_if: None,
            instance_op_ids: popkern_math::hash::FastHashMap::default(),
            last_result: None,
            selections: Vec::new(),
            provenance: Vec::new(),
            output_bodies: Vec::new(),
        };

        let feature_clone = node.feature.clone();
        let id = self.features.insert(node);
        self.timeline.push(id);
        self.body_manager.assign_feature(body, id);
        self.op_index.insert(op_id, id);

        // Register parameter scopes and qualified names.
        register_feature_params(&mut self.parameter_table, &feature_clone, id, label);

        let index = self.timeline.len() - 1;
        self.record_undo(TreeCommand::AddFeature {
            id,
            snapshot: Box::new(self.features[id].clone()),
            index,
        });

        id
    }

    /// Attach the authored form of a feature's selection arguments
    /// (diagnostics; see [`crate::node::SelectionRecord`]).
    pub fn set_selection_records(
        &mut self,
        id: FeatureId,
        records: Vec<crate::node::SelectionRecord>,
    ) -> Result<(), HistoryError> {
        let node = self
            .features
            .get_mut(id)
            .ok_or(HistoryError::FeatureNotFound)?;
        node.selections = records;
        Ok(())
    }

    /// Return the timeline as a slice of [`FeatureId`]s in evaluation order.
    pub fn timeline(&self) -> &[FeatureId] {
        &self.timeline
    }

    /// Look up a feature node by its [`FeatureId`].
    pub fn feature(&self, id: FeatureId) -> Option<&FeatureNode> {
        self.features.get(id)
    }

    /// Insert a new feature at a specific position in the timeline.
    ///
    /// All auto-inferred dependencies must appear before `index` in the
    /// timeline.  Returns [`HistoryError::DependencyAfterInsert`] if any
    /// dependency would be at or after the insertion point, and
    /// [`HistoryError::InvalidPosition`] if `index` is out of range.
    pub fn insert_feature_at(
        &mut self,
        index: usize,
        feature: Feature,
        label: &str,
    ) -> Result<FeatureId, HistoryError> {
        self.insert_feature_at_on(index, feature, label, None)
    }

    /// [`insert_feature_at`](Self::insert_feature_at) on `body` when
    /// `body` was made by `SeparatePieces` or served as one of a feature's
    /// several bodies: its entities carry the names
    /// of the body they were taken from, so the inferred body is wrong.
    ///
    /// # Errors
    ///
    /// As [`insert_feature_at`](Self::insert_feature_at).
    pub fn insert_feature_at_on(
        &mut self,
        index: usize,
        feature: Feature,
        label: &str,
        body: Option<BodyId>,
    ) -> Result<FeatureId, HistoryError> {
        if index > self.timeline.len() {
            return Err(HistoryError::InvalidPosition(index));
        }

        let op_id = OperationId(self.next_op_id);
        let depends_on = infer_dependencies(&feature, &self.op_index);

        // Validate: every dependency must appear before `index` in the timeline.
        let timeline_before = &self.timeline[..index];
        for &dep_id in &depends_on {
            if !timeline_before.contains(&dep_id) {
                let dep_label = self
                    .features
                    .get(dep_id)
                    .map(|n| n.label.clone())
                    .unwrap_or_else(|| String::from("<unknown>"));
                return Err(HistoryError::DependencyAfterInsert(dep_label));
            }
        }

        self.next_op_id += 1;
        let label = &self.mint_feature_label(&feature, label);

        let derived = resolve_body(
            &feature,
            &depends_on,
            &mut self.body_manager,
            &self.features,
        );
        let body = self.chosen_body(&feature, &depends_on, body, derived, false);

        let node = FeatureNode {
            feature,
            operation_id: op_id,
            label: label.to_string(),
            depends_on,
            suppressed: false,
            body,
            suppress_if: None,
            instance_op_ids: popkern_math::hash::FastHashMap::default(),
            last_result: None,
            selections: Vec::new(),
            provenance: Vec::new(),
            output_bodies: Vec::new(),
        };

        let feature_clone = node.feature.clone();
        let id = self.features.insert(node);
        self.timeline.insert(index, id);
        self.body_manager.assign_feature(body, id);
        self.op_index.insert(op_id, id);

        // Register parameter scopes and qualified names.
        register_feature_params(&mut self.parameter_table, &feature_clone, id, label);

        self.record_undo(TreeCommand::AddFeature {
            id,
            snapshot: Box::new(self.features[id].clone()),
            index,
        });

        Ok(id)
    }

    /// Insert a new feature at the current rollback position.
    ///
    /// Equivalent to [`insert_feature_at`](Self::insert_feature_at) with
    /// the current [`rollback_position`](Self::rollback_position) (or the
    /// end of the timeline if no rollback bar is set).
    ///
    /// # Errors
    ///
    /// Same as [`insert_feature_at`](Self::insert_feature_at).
    pub fn insert_feature_at_rollback(
        &mut self,
        feature: Feature,
        label: &str,
    ) -> Result<FeatureId, HistoryError> {
        self.insert_feature_at_rollback_on(feature, label, None)
    }

    /// [`insert_feature_at_rollback`](Self::insert_feature_at_rollback)
    /// on `body`, as [`insert_feature_at_on`](Self::insert_feature_at_on).
    ///
    /// # Errors
    ///
    /// As [`insert_feature_at`](Self::insert_feature_at).
    pub fn insert_feature_at_rollback_on(
        &mut self,
        feature: Feature,
        label: &str,
        body: Option<BodyId>,
    ) -> Result<FeatureId, HistoryError> {
        let index = self.rollback_index.unwrap_or(self.timeline.len());
        self.insert_feature_at_on(index, feature, label, body)
    }

    /// The body a feature lands on: the caller's `explicit` body when it
    /// is alive, the feature does not start a body, and either nothing
    /// the feature references chose a body (`derived`; when appending,
    /// `unreferenced`) or `explicit` was
    /// made by `SeparatePieces` or served as one of a feature's several
    /// bodies — its entities keep the names minted by the operations of
    /// the body they were taken from, so inferring the body from those
    /// names finds the source instead.
    fn chosen_body(
        &self,
        feature: &Feature,
        depends_on: &[FeatureId],
        explicit: Option<BodyId>,
        derived: BodyId,
        unreferenced: bool,
    ) -> BodyId {
        let Some(explicit) = explicit else {
            return derived;
        };
        let separated = self.features.values().any(|n| {
            (n.body == explicit && matches!(n.feature, Feature::SeparatePieces { .. }))
                || n.output_bodies.iter().any(|o| o.body == explicit)
        });
        if ((unreferenced && depends_on.is_empty()) || separated)
            && !crate::timeline::starts_new_body(feature)
            && self.body_manager.bodies().contains(&explicit)
        {
            explicit
        } else {
            derived
        }
    }

    /// Move an existing feature to a new position in the timeline.
    ///
    /// Validates that:
    /// 1. All dependencies of the moved feature appear before `new_index`.
    /// 2. No feature that depends on the moved feature would end up after it.
    ///
    /// Returns [`HistoryError::FeatureNotFound`] if `id` is not in the tree,
    /// [`HistoryError::InvalidPosition`] if `new_index` is out of range, or
    /// [`HistoryError::DependencyAfterInsert`] if the move would violate
    /// dependency ordering.
    pub fn reorder(&mut self, id: FeatureId, new_index: usize) -> Result<(), HistoryError> {
        // Find and remove from current position.
        let current_pos = self
            .timeline
            .iter()
            .position(|&fid| fid == id)
            .ok_or(HistoryError::FeatureNotFound)?;

        if new_index >= self.timeline.len() {
            return Err(HistoryError::InvalidPosition(new_index));
        }

        // Build the candidate timeline with the feature removed.
        let mut candidate = self.timeline.clone();
        candidate.remove(current_pos);

        // Clamp new_index to the valid range after removal.
        let insert_at = new_index.min(candidate.len());

        // Check 1: all dependencies of `id` must appear before `insert_at`.
        if let Some(node) = self.features.get(id) {
            let before = &candidate[..insert_at];
            for dep_id in &node.depends_on {
                if !before.contains(dep_id) {
                    let dep_label = self
                        .features
                        .get(*dep_id)
                        .map(|n| n.label.clone())
                        .unwrap_or_else(|| String::from("<unknown>"));
                    return Err(HistoryError::DependencyAfterInsert(dep_label));
                }
            }
        }

        // Check 2: any feature that depends on `id` must not appear before `insert_at`.
        for &fid in &candidate[..insert_at] {
            if let Some(node) = self.features.get(fid)
                && node.depends_on.contains(&id)
            {
                let dep_label = node.label.clone();
                return Err(HistoryError::DependencyAfterInsert(dep_label));
            }
        }

        // Record the undo command before applying.
        // `insert_at` after removal mirrors the clamped logic below.
        let mut candidate_len = self.timeline.len();
        candidate_len -= 1; // account for the remove
        let final_index = new_index.min(candidate_len);

        self.record_undo(TreeCommand::ReorderFeature {
            id,
            old_index: current_pos,
            new_index: final_index,
        });

        // Apply the reorder.
        self.timeline.remove(current_pos);
        let insert_at = new_index.min(self.timeline.len());
        self.timeline.insert(insert_at, id);

        Ok(())
    }

    /// Suppress a feature, skipping it during replay.
    ///
    /// If the feature is already suppressed this is a no-op.
    pub fn suppress(&mut self, id: FeatureId) {
        if let Some(node) = self.features.get_mut(id)
            && !node.suppressed
        {
            node.suppressed = true;
            self.record_undo(TreeCommand::Suppress { id });
        }
    }

    /// Unsuppress a previously suppressed feature.
    ///
    /// If the feature is not suppressed this is a no-op.
    pub fn unsuppress(&mut self, id: FeatureId) {
        if let Some(node) = self.features.get_mut(id)
            && node.suppressed
        {
            node.suppressed = false;
            self.record_undo(TreeCommand::Unsuppress { id });
        }
    }

    /// Modify a feature's parameters.
    ///
    /// Records an undo command and re-infers dependencies. The step
    /// cache needs no invalidation: its keys change with the edit.
    pub fn modify_feature(&mut self, id: FeatureId, feature: Feature) {
        // Check existence first; bail early if not found.
        if !self.features.contains_key(id) {
            return;
        }

        let old = self.features[id].feature.clone();

        // PK-280: a pure parameter tweak of an analytic dress-up
        // feature can refresh the cached post-feature snapshot in
        // place (crate-level in-place modifiers), so only DOWNSTREAM
        // features replay. Attempted before the edit is applied;
        // any decline falls through to the full invalidation below.
        let in_place = self.try_parameter_tweak_in_place(id, &old, &feature);

        self.features[id].feature = feature.clone();

        // Re-infer dependencies using the op_index for O(1) lookup.
        let new_deps = infer_dependencies(&self.features[id].feature, &self.op_index);
        self.features[id].depends_on = new_deps;

        self.record_undo(TreeCommand::ModifyFeature {
            id,
            old: Box::new(old),
            new: Box::new(feature),
        });

        // Cached states are content-addressed, so the edit cannot be
        // served stale ones. When the in-place route served, pin its
        // refreshed state at the feature under the edited step's key:
        // scrubbing shows it at once; the next replay still executes
        // the feature, because a pinned state carries no evidence.
        if let (Some(refreshed), Some(pos)) =
            (in_place, self.timeline.iter().position(|&fid| fid == id))
        {
            let tolerance = popkern_core::tolerance::Tolerance::default();
            let keys = self.step_keys(pos + 1, &tolerance);
            let body = self.features[id].body;
            if let (Some(Some(key)), Some(before)) = (keys.get(pos), self.cached_state_at(pos)) {
                let state = before.with_body(body, refreshed, id);
                self.cache.pin_chain_state(pos, *key, state);
            }
        }
    }
}
