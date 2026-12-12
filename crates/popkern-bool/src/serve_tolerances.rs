//! The boolean serve's tolerance step (split from `operation_serve.rs`
//! under the line budget; tolerant-modeling-foundations T2, T4): the
//! served result's edges settled by the tolerance policy, and the
//! declines a trim past the growth bound or the ceiling forces.

use std::collections::BTreeSet;

use popkern_core::geometry::Point3;
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::topology::{BRep, EdgeHandle, HalfEdgeHandle};

use crate::error::BoolError;
use crate::serve_region::Carried;

/// The positions of the ends of the edge whose canonical half-edge is `he`.
fn edge_ends(brep: &BRep, he: HalfEdgeHandle) -> Option<[Point3; 2]> {
    let h = brep.half_edges.get(he)?;
    let next = brep.half_edges.get(h.next)?;
    Some([
        brep.vertices.get(h.origin)?.position,
        brep.vertices.get(next.origin)?.position,
    ])
}

/// The carried edges of `result` the cellular assembly re-authored: a fin
/// whose trim is neither its source edge's trim nor its reverse, a curve
/// that is neither the source's nor the source run the other way, or ends
/// that moved (the assembly's report, read against each carried edge's
/// source in `operands`, by operand index).
pub(crate) fn reauthored_carried(
    result: &BRep,
    carried: &Carried,
    operands: &[&BRep],
) -> BTreeSet<EdgeHandle> {
    carried
        .sources
        .iter()
        .filter(|&(re, &(operand, se))| {
            operands
                .get(operand.index())
                .is_none_or(|source| !kept_from_source(result, re, source, se))
        })
        .map(|(re, _)| re)
        .collect()
}

fn kept_from_source(result: &BRep, re: EdgeHandle, source: &BRep, se: EdgeHandle) -> bool {
    let (Some(r), Some(s)) = (result.edges.get(re), source.edges.get(se)) else {
        return false;
    };
    let same_curve = match (&r.curve, &s.curve) {
        (None, None) => true,
        (Some(a), Some(b)) => {
            a.geometry == b.geometry
                && ((a.t_start, a.t_end) == (b.t_start, b.t_end)
                    || (a.t_start, a.t_end) == (b.t_end, b.t_start))
        }
        _ => false,
    };
    if !same_curve {
        return false;
    }
    let ends = |b: &BRep, he| {
        edge_ends(b, he).map(|[p, q]| {
            let key = |x: Point3| (x.x.to_bits(), x.y.to_bits(), x.z.to_bits());
            let (a, c) = (key(p), key(q));
            if a <= c { (a, c) } else { (c, a) }
        })
    };
    if ends(result, r.half_edge).is_none() || ends(result, r.half_edge) != ends(source, s.half_edge)
    {
        return false;
    }
    // Each fin keeps a source fin's trim (or its reverse) on the same
    // surface: a fin whose trim stands as in its operand but whose face
    // took a coincident neighbour's surface strays from it (a carried edge
    // 3.9e-6 off in an N-ary union).
    fn surface(b: &BRep, h: HalfEdgeHandle) -> Option<&SurfaceGeometry> {
        let he = b.half_edges.get(h)?;
        let face = b.faces.get(b.loops.get(he.loop_)?.face)?;
        face.surface.as_ref().map(|s| &s.geometry)
    }
    let source_fins: Vec<(&Pcurve, Option<&SurfaceGeometry>)> = source
        .edge_fins(se)
        .into_iter()
        .filter_map(|h| {
            Some((
                source.half_edges.get(h)?.pcurve.as_ref()?,
                surface(source, h),
            ))
        })
        .collect();
    result.edge_fins(re).into_iter().all(|h| {
        let Some(pc) = result.half_edges.get(h).and_then(|he| he.pcurve.as_ref()) else {
            return false;
        };
        let on = surface(result, h);
        let same_surface = |ss: &Option<&SurfaceGeometry>| match (ss, &on) {
            (Some(a), Some(b)) => std::ptr::eq(*a, *b) || a == b,
            (None, None) => true,
            _ => false,
        };
        source_fins
            .iter()
            .any(|(st, ss)| *st == pc && same_surface(ss))
            || source_fins
                .iter()
                .any(|(st, ss)| same_surface(ss) && st.reversed() == *pc)
    })
}

/// Settle `result`'s edges the boolean built and the carried edges it
/// re-authored anywhere between assembly and serve (the assembly, the
/// pcurve completion and junction reconciliation, the output repairs:
/// read against each carried edge's source in `operands`), and its
/// vertices; decline where a trim disagrees with its curve past what a
/// stamp may cover. Untouched carried edges keep their operands' stamps
/// (measuring every edge made a disc's 64th slot cut 3.6x its first). The
/// edges are those the boolean reports by construction, never inferred
/// from where an edge lies; a carried edge without a source is measured.
pub(crate) fn settle_served(
    result: &mut BRep,
    carried: &Carried,
    operands: &[&BRep],
) -> Result<(), BoolError> {
    let reauthored = reauthored_carried(result, carried, operands);
    let measured: BTreeSet<_> = result
        .edges
        .keys()
        .filter(|&e| {
            !carried.edges.contains_key(e)
                || !carried.sources.contains_key(e)
                || reauthored.contains(&e)
        })
        .collect();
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
