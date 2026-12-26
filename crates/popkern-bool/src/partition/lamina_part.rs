//! The part of a sheet the regions it lies in select (PK-978 stage 2).
//!
//! A lamina contributes no membership bit, so both sides of each of its
//! complex faces lie in one membership class: the solids' region the
//! piece of sheet passes through. Sheet ∩ solid keeps the lamina faces
//! inside the solid, sheet − solid those outside, each once, in the
//! sheet's own sense. An edge of a kept face that no other kept face shares
//! is the sheet's boundary, held by one side ([`BRep::open_edge_side`]). A sheet
//! face lying on another body's face (a coincident patch) is not
//! decided here: it declines, and the caller falls back.

use popkern_core::topology::BRep;

use super::{BodySet, Partition};
use crate::error::BoolError;
use crate::merge::fragment_classify::FragmentSelection;

fn declined(reason: String) -> BoolError {
    BoolError::MergeFailed {
        stage: "Merge".to_string(),
        reason: format!("partition: {reason}"),
    }
}

/// `body`, assembled from kept faces some of whose edges no other kept
/// face shares, in the core's open-boundary form (module doc), with its
/// pcurves completed and `validate_all` clean.
pub(super) fn open_sheet(mut body: BRep) -> Result<BRep, BoolError> {
    body.recompute_pcurves_where_missing()
        .map_err(|e| BoolError::ValidationFailed(format!("sheet pcurves: {e}")))?;
    // A sheet bounds no volume: its faces lie in the void, both sides.
    body.settle_open_shells();
    // Its edges' agreement with their trims, settled by the tolerance
    // policy before validation reads the stamp (a sheet split's edge read
    // 1.1e-6 off its trims, unstamped).
    body.record_measured_edge_tolerances_admitting(|_| true);
    body.settle_vertices_under_their_edges();
    let findings = body.validate_all();
    if !findings.is_empty() {
        return Err(BoolError::ValidationFailed(format!(
            "partition sheet result: {findings:?}"
        )));
    }
    Ok(body)
}

impl Partition {
    /// The faces of sheet operand `sheet` lying in regions whose
    /// bodies `keep` accepts, as one sheet body (empty when none are).
    ///
    /// # Errors
    ///
    /// [`BoolError::DegenerateInput`] when `sheet` names no sheet
    /// operand; [`BoolError::MergeFailed`] when a sheet face lies on
    /// another body's face or its two sides disagree on membership;
    /// [`BoolError::ValidationFailed`] when the assembled sheet does
    /// not validate.
    pub(crate) fn lamina_part(
        &self,
        sheet: usize,
        keep: impl Fn(&BodySet) -> bool,
    ) -> Result<BRep, BoolError> {
        let lift = &self.built.complex.lift;
        let c = &lift.complex;
        if sheet >= self.body_count || !c.lamina_operands.contains(sheet) {
            return Err(BoolError::DegenerateInput(format!(
                "body {sheet} is not a sheet of the partition"
            )));
        }
        let membership = |shell: Option<crate::complex::ids::ShellId>| {
            shell
                .and_then(|s| c.shells[s.index()].membership.as_ref())
                .map(|m| BodySet::of(&m.iter().collect::<Vec<_>>()))
        };
        let mut selections = vec![
            FragmentSelection {
                keep: false,
                flip: false,
            };
            self.built.fragments.len()
        ];
        let mut kept = 0usize;
        for (fi, face) in c.faces.iter().enumerate() {
            let Some(primary) = face.owners.first() else {
                continue;
            };
            if primary.operand != sheet {
                if let Some(other) = face.owners.iter().find(|o| o.operand == sheet) {
                    return Err(declined(format!(
                        "sheet face {:?} lies on a face of body {}",
                        other.face, primary.operand
                    )));
                }
                continue;
            }
            let (ahead, behind) = (
                membership(face.sides[0].shell),
                membership(face.sides[1].shell),
            );
            let Some(bodies) = ahead.filter(|a| Some(*a) == behind) else {
                return Err(declined(format!(
                    "sheet face {fi} has sides in regions of different bodies ({ahead:?}, {behind:?})"
                )));
            };
            if !keep(&bodies) {
                continue;
            }
            if let Some(sel) = face
                .source_fragments
                .first()
                .and_then(|&f| selections.get_mut(f))
            {
                *sel = FragmentSelection {
                    keep: true,
                    flip: false,
                };
                kept += 1;
            }
        }
        if kept == 0 {
            return Ok(BRep::new());
        }
        let operands: Vec<&BRep> = self.bodies.iter().collect();
        let mut carried = crate::serve_region::Carried::default();
        let body = crate::cellular::assemble::cellular_assemble(
            &self.built.graph,
            (&self.built.fragments, &self.built.links),
            &selections,
            &operands,
            true,
            &mut carried,
            Default::default(),
            None,
        )
        .map_err(|d| d.into_error())?;
        open_sheet(body)
    }
}

#[cfg(test)]
#[path = "lamina_part_tests.rs"]
mod tests;
