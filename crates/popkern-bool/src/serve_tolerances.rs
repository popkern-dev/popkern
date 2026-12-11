//! The boolean serve's tolerance step (split from `operation_serve.rs`
//! under the line budget; tolerant-modeling-foundations T2, T4): the
//! served result's edges settled by the tolerance policy, and the
//! declines a trim past the growth bound or the ceiling forces.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use crate::error::BoolError;
use crate::serve_region::Carried;

/// A cheap signature of a carried fin: its trim's image and its edge's
/// curve at three fractions each, with their parameter ranges, enough to
/// tell a fin the output repairs re-authored (its trim, or its curve when
/// a junction moved a vertex) from one left as it was.
pub(crate) type TrimSignatures =
    std::collections::BTreeMap<HalfEdgeHandle, (Option<FaceHandle>, [f64; 12])>;

/// The fins of `result`'s carried edges before the output repairs.
pub(crate) fn carried_trim_signatures(result: &BRep, carried: &Carried) -> TrimSignatures {
    result
        .half_edges
        .iter()
        .filter(|(_, h)| carried.edges.contains_key(h.edge))
        .map(|(k, _)| (k, (face_of(result, k), signature(result, k))))
        .collect()
}

fn face_of(brep: &BRep, he: HalfEdgeHandle) -> Option<FaceHandle> {
    let h = brep.half_edges.get(he)?;
    brep.loops.get(h.loop_).map(|l| l.face)
}

fn signature(brep: &BRep, he: HalfEdgeHandle) -> [f64; 12] {
    let mut sig = [f64::NAN; 12];
    let Some(h) = brep.half_edges.get(he) else {
        return sig;
    };
    if let Some(pc) = h.pcurve.as_ref() {
        let (a, z) = (pc.t_start, pc.t_end);
        let (p, q, r) = (pc.point_at(a), pc.point_at(0.5 * (a + z)), pc.point_at(z));
        sig[..6].copy_from_slice(&[p.x + p.y, q.x, q.y, r.x + r.y, a, z]);
    }
    if let Some(c) = brep.edges.get(h.edge).and_then(|e| e.curve.as_ref()) {
        let (a, z) = (c.t_start, c.t_end);
        let g = &c.geometry;
        let (p, q, r) = (g.point_at(a), g.point_at(0.5 * (a + z)), g.point_at(z));
        sig[6..].copy_from_slice(&[p.x + p.y + p.z, q.x, q.y + q.z, r.x + r.y + r.z, a, z]);
    }
    sig
}

/// Bitwise equality: a NaN slot (no trim, no curve) equals itself.
fn same(a: &[f64; 12], b: &[f64; 12]) -> bool {
    a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

/// Settle `result`'s edges the boolean built and the carried edges whose
/// trims the output repairs re-authored (`before`: carried edges 4.9e-6
/// and 8.5e-6 off their trims, unstamped, on faces the serve region reads
/// intact), and its vertices; decline where a trim disagrees with its
/// curve past what a stamp may cover. Untouched carried edges keep their
/// operands' stamps (measuring every edge made a disc's 64th slot cut
/// 3.6x its first).
pub(crate) fn settle_served(
    result: &mut BRep,
    carried: &Carried,
    before: &TrimSignatures,
) -> Result<(), BoolError> {
    // Edges built here, and carried edges on faces the assembly touched
    // (a fragment's carried trims re-authored there: 1.3e-6..3.9e-6 off
    // in three-body folds, operands clean at entry).
    let region = crate::serve_region::ServeRegion::of(result, carried);
    let mut measured: std::collections::BTreeSet<_> = result
        .edges
        .keys()
        .filter(|&e| !carried.edges.contains_key(e) || region.admits_edge(result, e))
        .collect();
    // A carried edge is measured when one of its fins is new (a repair
    // rebuilt the loop), moved to another face, or re-authored.
    for (h, he) in &result.half_edges {
        if !carried.edges.contains_key(he.edge) || measured.contains(&he.edge) {
            continue;
        }
        let kept = before.get(&h).is_some_and(|(face, sig)| {
            *face == face_of(result, h) && same(&signature(result, h), sig)
        });
        if !kept {
            measured.insert(he.edge);
        }
    }
    let settled = result.settle_measured_edges_admitting(|e| measured.contains(&e));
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
