//! What the vertex table decides for the cellular graph (plan §4.3a):
//! where operand vertices and record ends sit, the paves splitting
//! records and operand edges, and the record/edge common blocks.
//!
//! The table is built before any graph entity, from the operands, the
//! processed records and the interfering edge-face hits, so every node
//! the graph inserts for a resolved vertex sits at its anchor. A
//! declined table leaves the graph its own snap-then-adopt identity
//! (`graph_identity`).

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::attempt::Climb;
use popkern_core::geometry::Point3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, VertexHandle};

use crate::decision::BoolDecision;
use crate::intersect::{IntersectionRecord, IntersectionResult};
use crate::intersect_edge_face::EdgeFaceHit;
use crate::tolerance_zone::table::{RecordEdgeBlock, RecordEnds};

/// The table's decisions, or none of them under graph identity.
#[derive(Default)]
pub(super) struct VertexIdentity {
    /// The edge-face hits the graph splits operand edges at, under
    /// graph identity; the table splits them at `hit_paves`.
    pub hits: Vec<EdgeFaceHit>,
    /// The operand edges the table's hits lie on: (operand, edge, the
    /// group's anchor, the hit's own place).
    pub hit_paves: Vec<(usize, EdgeHandle, Point3, Point3)>,
    /// Each record's ends and paves; `None` under graph identity.
    pub ends: Option<Vec<RecordEnds>>,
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

impl VertexIdentity {
    /// Whether the graph decides vertices itself: the table is off or
    /// declined, and the graph's split passes and snaps run.
    pub(super) fn graph_identity(&self) -> bool {
        self.ends.is_none()
    }

    /// Split the operand edges in `graph` at their hits: under the table
    /// at the vertices it decided where an edge holds them (`hit_paves`),
    /// else at the hits' own places.
    pub(super) fn split_edges_at_hits(
        &self,
        graph: &mut crate::merge::graph::IntersectionGraph,
        snap_tol: f64,
        breps: Option<(&[&BRep], f64)>,
    ) {
        if self.graph_identity() {
            crate::merge::graph_split_node::split_edges_at_face_hits(
                graph,
                &self.hits,
                snap_tol,
                breps,
                [0, 1],
            );
        } else {
            crate::merge::graph_paves::split_operand_edges_at_hits(
                graph,
                &self.hit_paves,
                snap_tol,
                breps,
            );
        }
    }
}

popkern_core::ladder! {
    /// Who decides a boolean's vertices.
    pub(crate) enum IdentityRung: "vertex identity" {
        /// The vertex table: every candidate resolved together.
        Table => "vertex table",
        /// The graph as it is built: snap to a node, or make one.
        Graph => "graph identity",
    }
}

/// Decide the graph's vertices over `records`, returning the records as
/// the graph inserts them.
pub(super) fn decide(
    operands: (&BRep, &BRep),
    ix: &IntersectionResult,
    mut records: Vec<IntersectionRecord>,
    tolerance: &Tolerance,
    partial_overlaps: bool,
) -> (Vec<IntersectionRecord>, VertexIdentity) {
    let mut climb = Climb::new(&IdentityRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            IdentityRung::Table => {
                match by_table(operands, ix, &mut records, tolerance, partial_overlaps) {
                    Ok(identity) => {
                        climb.served();
                        return (records, identity);
                    }
                    Err(decline) => climb.fell_back(BoolDecision::VertexTableFallback { decline }),
                }
            }
            IdentityRung::Graph => climb.served(),
        }
    }
    by_graph(operands, ix, records, tolerance)
}

/// The table over `records`: a closed record whose closure no other
/// entity needs closes at one of its paves (`tolerance_zone::closure`),
/// and the table is rebuilt over the moved records, so its ends, paves
/// and blocks describe them. A moved record is the same curve closed
/// elsewhere, and stays moved when the table then declines.
fn by_table(
    (a, b): (&BRep, &BRep),
    ix: &IntersectionResult,
    records: &mut [IntersectionRecord],
    tolerance: &Tolerance,
    partial_overlaps: bool,
) -> Result<VertexIdentity, Option<crate::tolerance_zone::resolve::ResolutionDecline>> {
    use crate::tolerance_zone::{candidates, table};
    let linear = tolerance.linear();
    // The operand edges split only at the hits that are interferences
    // (on their face), the table's own candidates.
    let mut hits = candidates::interfering_hits((a, b), ix, records, linear);
    let mut table = table::build((a, b), (&hits, &ix.contacts), records, linear);
    let moves = table.closure_moves(records);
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
        hits = candidates::interfering_hits((a, b), ix, records, linear);
        table = table::build((a, b), (&hits, &ix.contacts), records, linear);
    }
    let Some(ends) = table.record_ends(records.len()) else {
        return Err(table.resolution.as_ref().err().cloned());
    };
    Ok(VertexIdentity {
        vertex_anchors: table.operand_vertex_anchors(),
        operand_paves: table.operand_edge_paves(),
        hit_paves: table.hit_edge_paves(),
        common_blocks: if partial_overlaps {
            table.record_edge_blocks(
                crate::tolerance_zone::operands::Operands::two([a, b]),
                records,
                linear,
            )
        } else {
            Vec::new()
        },
        ends: Some(ends),
        reaches: table.vertex_reaches(records),
        contacts: table.isolated_contacts((a, b), linear),
        hits,
    })
}

/// The graph's own identity: the closed records close at an edge-face
/// hit on them (`record_rotation`), and each surface contact is kept once
/// by place (within the tolerance), for the contact reading (W3b).
fn by_graph(
    operands: (&BRep, &BRep),
    ix: &IntersectionResult,
    records: Vec<IntersectionRecord>,
    tolerance: &Tolerance,
) -> (Vec<IntersectionRecord>, VertexIdentity) {
    let linear = tolerance.linear();
    let hits = crate::tolerance_zone::candidates::interfering_hits(operands, ix, &records, linear);
    let records = records
        .iter()
        .map(|r| {
            super::record_rotation::rotate_closed_record_to_hits(r, &ix.edge_face_hits, tolerance)
        })
        .collect();
    let mut contacts: Vec<Point3> = Vec::new();
    for c in &ix.contacts {
        if contacts.iter().all(|p| p.distance_to(&c.point) > linear) {
            contacts.push(c.point);
        }
    }
    let identity = VertexIdentity {
        hits,
        contacts,
        ..VertexIdentity::default()
    };
    (records, identity)
}

#[cfg(test)]
#[path = "vertex_identity_tests.rs"]
mod tests;
