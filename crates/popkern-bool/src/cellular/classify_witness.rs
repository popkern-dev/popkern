//! The record-side witness overrides (PK-494): per-face outward signs
//! calibrated from the ray verdicts' consensus, and the minority verdicts
//! that contradict them.

use crate::error::{BoolOperation, PointClassification};
use crate::merge::fragment_classify::FragmentSelection;
use crate::merge::graph::Operand;
use crate::merge::walk::Fragment;
use crate::record_side_witness::RecordVote;

use super::classify_fragments::selection_for;

/// One ray-classified fragment's votes: its place among the selections,
/// its verdict, its contact orientation and the votes.
pub(super) type PendingWitness = (usize, PointClassification, Option<bool>, Vec<RecordVote>);

/// Override each verdict the calibrated signs contradict.
pub(super) fn override_minorities(
    op: BoolOperation,
    fragments: &[Fragment],
    witness_pending: &[PendingWitness],
    selections: &mut [FragmentSelection],
) {
    // Post-pass: calibrate per-face outward signs from the ray-verdict
    // consensus and override minority mismatches (PK-494 layer 3).
    if !witness_pending.is_empty() {
        let all: Vec<(
            PointClassification,
            Vec<crate::record_side_witness::RecordVote>,
        )> = witness_pending
            .iter()
            .map(|(_, c, _, v)| (*c, v.clone()))
            .collect();
        let signs = crate::record_side_witness::calibrate_face_signs(&all);
        for (idx, class, cooriented, votes) in witness_pending {
            // OPERAND-A-ONLY overrides (see the collection comment):
            // tool-side fragments carry walk phantom semantics that
            // their ray verdicts encode deliberately (PK-428
            // keyed-bore class — both measured regressions were
            // B-side, and confidence does not discriminate: the
            // keyed phantom was contested while the coil-end
            // void-backed sliver reads confidently wrong at 50+
            // turns). Workpiece-side fragments have no such
            // semantics.
            if fragments[*idx].face.operand != Operand::A {
                continue;
            }
            let Some(witness) = crate::record_side_witness::calibrated_verdict(votes, &signs)
            else {
                continue;
            };
            if witness == *class {
                continue;
            }
            let fragment = &fragments[*idx];
            if popkern_core::trace::trace_enabled("cellular")
                || popkern_core::trace::trace_enabled("boolean")
            {
                eprintln!(
                    "  [record-side] {:?} ray {class:?} -> calibrated witness {witness:?}",
                    fragment.face
                );
            }
            selections[*idx] = selection_for(op, fragment.face.operand, witness, *cooriented);
        }
    }
}
