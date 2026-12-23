//! Which of an arrangement's fragments a selection rung keeps.

use super::Arrangement;
use crate::complex::serve::SelectionRung;
use crate::error::BoolDiagnostics;

/// Which fragments of an [`Arrangement`] a rung keeps.
pub(crate) struct Selection {
    pub(super) selections: Vec<crate::merge::fragment_classify::FragmentSelection>,
    pub(super) winding: crate::cellular::operand_winding::SharedWinding,
    pub(super) flipped_b: bool,
    pub(super) split: Option<crate::complex::split_plan::SplitPlan>,
}

impl Arrangement<'_> {
    /// The fragments `rung` keeps. The cell complex decides every
    /// fragment by region membership, one skin per same-domain face, one
    /// folded-normal convention (no winding vote, PK-976); the cellular
    /// classifier each by the cells a sample point of it bounds.
    pub(crate) fn select(&self, rung: SelectionRung) -> Result<Selection, BoolDiagnostics> {
        let operands = [self.original_a, self.original_b];
        let complex_input = crate::complex::pipeline::ComplexInput {
            graph: &self.graph,
            fragments: &self.fragments,
            operands: &operands,
            boxes: &[
                &self.intersection_result.aabbs_a[..],
                &self.intersection_result.aabbs_b[..],
            ],
            overlaps: &self.overlap_pairs,
            tolerance: self.tolerance,
            frontier: &self.frontier,
            laminae: &operands.map(|b| b.body_kind() == popkern_core::topology::BodyKind::Sheet),
        };
        let split = match rung {
            SelectionRung::Complex => false,
            SelectionRung::ComplexSplit => true,
            SelectionRung::Cellular => return self.select_cellular(&complex_input),
        };
        let (selections, split) =
            crate::complex::serve::complex_selections(&complex_input, self.op, split)?;
        let flipped_b = crate::complex::serve::b_reversed(&self.fragments, &selections, self.op);
        Ok(Selection {
            selections,
            winding: Default::default(),
            flipped_b,
            split,
        })
    }

    fn select_cellular(
        &self,
        complex_input: &crate::complex::pipeline::ComplexInput<'_>,
    ) -> Result<Selection, BoolDiagnostics> {
        let ix = self.intersection_result;
        let mut selections = crate::cellular::classify_fragments::classify_fragments_cellular(
            &self.fragments,
            &self.graph,
            self.original_a,
            self.original_b,
            self.op,
            self.tolerance,
            &ix.coincidence.face_overlaps,
            (&ix.aabbs_a, &ix.aabbs_b),
        )?;
        // A mixed-sense pair wires as a same-sense pair (PK-913): B's
        // kept fragments flip when every shared record says it winds
        // opposite to A, and its carried far faces reverse with them
        // (PK-916).
        let (winding, flipped_b) = crate::cellular::operand_winding::agree_operand_winding(
            &self.graph,
            &self.fragments,
            &mut selections,
        );
        if crate::complex_shadow::shadow_enabled() {
            crate::complex::shadow_compare::shadow_compare(complex_input, &selections, self.op);
        }
        Ok(Selection {
            selections,
            winding,
            flipped_b,
            split: None,
        })
    }
}
