//! The boolean serve's tolerance step (split from `operation_serve.rs`
//! under the line budget; tolerant-modeling-foundations T2, T4): the
//! served result's edges settled by the tolerance policy, and the
//! declines a trim past the growth bound or the ceiling forces.

use popkern_core::topology::BRep;

use crate::error::BoolError;
use crate::serve_region::Carried;

/// Settle `result`'s edges the boolean built and the carried edges it
/// re-authored anywhere between assembly and serve (compared with their
/// sources where the assembly finished, then every write read from the
/// edit journal: the pcurve completion, junction reconciliation, the
/// output repairs; PK-1394), and its vertices; decline where a trim disagrees with its curve past what a
/// stamp may cover. Untouched carried edges keep their operands' stamps
/// (measuring every edge made a disc's 64th slot cut 3.6x its first). The
/// edges are those the boolean reports by construction, never inferred
/// from where an edge lies; a carried edge without a source is measured.
pub(crate) fn settle_served(result: &mut BRep, carried: &Carried) -> Result<(), BoolError> {
    let unchanged = carried.unchanged(result);
    let settled = result.settle_measured_edges_admitting(|e| !unchanged.contains_key(e));
    let raised = settled.raised_edges.clone();
    // Every vertex an edge's tube exceeds holds it (tolerance policy).
    result.settle_vertices_under_their_edges();
    // An edge whose trims miss its curve past the model's ceiling fails
    // `validate()`: decline instead of serving it (PK-911: a mixed-sense
    // disc ∩ inward-boss served four record edges whose pcurves ran
    // against their curves, 4.0 off). The decline is what lets the
    // mixed-sense rescue retry with the inward operand reversed.
    // Past the growth bound the policy leaves it unstamped (`Admit`): the
    // same decline, or the rescue never runs (tier 20119: trims 0.64 off).
    if settled.exposed_edges > 0 {
        return Err(BoolError::ValidationFailed(format!(
            "{} edge(s): curves and trims disagree past the growth bound; declining",
            settled.exposed_edges
        )));
    }
    if let Some((edge, measured)) = raised
        .iter()
        .filter_map(|&e| Some((e, result.edges.get(e)?.tolerance?)))
        .find(|&(_, t)| t > result.max_imprecision)
    {
        return Err(BoolError::ValidationFailed(format!(
            "edge {edge:?}: its curve and trims disagree by {measured:.3e}, past the model's \
             max imprecision {:.1e}; declining rather than serving it",
            result.max_imprecision
        )));
    }
    Ok(())
}
