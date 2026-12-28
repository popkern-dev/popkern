//! What the vertex table decides for the cellular graph (plan §4.3a):
//! where operand vertices and record ends sit, the paves splitting
//! records and operand edges, and the record/edge common blocks.
//!
//! The table is built before any graph entity, from the operands, the
//! processed records and the interfering edge-face hits, so every node
//! the graph inserts for a resolved vertex sits at its anchor. It is the
//! only identity authority: a table that declines declines the boolean, as it
//! does the partition.

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::geometry::Point3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, VertexHandle};

use crate::intersect::{IntersectionRecord, IntersectionResult};
use crate::tolerance_zone::resolve::ResolutionDecline;
use crate::tolerance_zone::table::{RecordEdgeBlock, RecordEnds};

/// The table's decisions.
pub(super) struct VertexIdentity {
    /// The operand edges the table's hits lie on: (operand, edge, the
    /// group's anchor, the hit's own place).
    pub hit_paves: Vec<(usize, EdgeHandle, Point3, Point3)>,
    /// Each record's ends and paves.
    pub ends: Vec<RecordEnds>,
    /// Where each operand's table-held vertices sit.
    pub vertex_anchors: [HashMap<VertexHandle, Point3>; 2],
    /// The operand edges' paves: (operand, edge, anchor).
    pub operand_paves: Vec<(usize, EdgeHandle, Point3)>,
    /// Records, or pieces, along operand edges (partial-overlap scenes).
    pub common_blocks: Vec<RecordEdgeBlock>,
    /// Each decided vertex's anchor and grown tolerance.
    pub reaches: Vec<(Point3, f64)>,
    /// The touches on no record (`VertexTable::isolated_contacts`): the
    /// result gets a vertex there on each face holding it.
    pub contacts: Vec<Point3>,
}

/// Decides the graph's vertices over `records` and returns the records as
/// the graph inserts them, with what was decided: a closed record whose closure no other
/// entity needs closes at one of its paves (`tolerance_zone::closure`),
/// and the table is rebuilt over the moved records, so its ends, paves
/// and blocks describe them. A moved record is the same curve closed
/// elsewhere.
pub(super) fn decide(
    (a, b): (&BRep, &BRep),
    ix: &IntersectionResult,
    mut records: Vec<IntersectionRecord>,
    tolerance: &Tolerance,
    shared_areas: bool,
) -> Result<(Vec<IntersectionRecord>, VertexIdentity), ResolutionDecline> {
    use crate::tolerance_zone::{candidates, table};
    let linear = tolerance.linear();
    // The operand edges split only at the hits that are interferences
    // (on their face), the table's own candidates.
    let mut hits = candidates::interfering_hits((a, b), ix, &records, linear);
    let mut table = table::build((a, b), (&hits, &ix.contacts), &records, linear);
    let moves = table.closure_moves(&records);
    if moves.iter().any(Option::is_some) {
        for (record, mv) in records.iter_mut().zip(&moves) {
            let moved =
                mv.and_then(|m| super::record_rotation::rotate_closed_record_at(record, m.s, m.at));
            if let Some(moved) = moved {
                *record = moved;
            }
        }
        crate::complex_shadow::subsumed_pass_fired(
            "closure_moved",
            moves.iter().flatten().count(),
            0.0,
        );
        hits = candidates::interfering_hits((a, b), ix, &records, linear);
        table = table::build((a, b), (&hits, &ix.contacts), &records, linear);
    }
    let ends = table.record_ends(records.len())?;
    let identity = VertexIdentity {
        vertex_anchors: table.operand_vertex_anchors(),
        operand_paves: table.operand_edge_paves(),
        hit_paves: table.hit_edge_paves(),
        common_blocks: if shared_areas {
            table.record_edge_blocks(
                crate::tolerance_zone::operands::Operands::two([a, b]),
                &records,
                linear,
            )
        } else {
            Vec::new()
        },
        ends,
        reaches: table.vertex_reaches(&records),
        contacts: table.isolated_contacts((a, b), linear),
    };
    Ok((records, identity))
}

#[cfg(test)]
#[path = "vertex_identity_tests.rs"]
mod tests;
