//! The partition's vertex identity: one vertex table over all its
//! bodies (W4, foundations-completion "W4 design").
//!
//! Every overlapping pair's interferences enter one table
//! (`tolerance_zone::table_over`); its resolution decides every record
//! end and pave and every operand vertex's place, records of different
//! pairs meeting on a shared face among them. The graph is built from
//! it as the two-operand cellular graph is: each body's topology at
//! the table's anchors, operand edges split at its hits and paves, each
//! pair's records inserted at their ends and paves. It is the only
//! identity authority: a table that declines declines the partition,
//! its reason carried in the error (the graph's own identity, with its
//! after-the-fact crossing split, was a fallback rung, deleted once the
//! full three-body tier showed it never taken; foundations-completion
//! "W4 step 4").

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::intersect::{IntersectionRecord, IntersectionResult};
use crate::merge::graph::{IntersectionGraph, Operand};
use crate::tolerance_zone::table_over::{PairInterference, TableOver, build_over};

/// One overlapping body pair: its bodies, its intersection and the
/// records its graph inserts (coincidence residues dropped, tangent
/// records gone to the contact reading).
pub(super) struct PairRecords {
    /// The pair's bodies, its records' `face_a` on the first.
    pub bodies: [usize; 2],
    /// Its intersection.
    pub ix: IntersectionResult,
    /// Its records.
    pub records: Vec<IntersectionRecord>,
}

/// Build `graph` over `bodies` and `pairs` with the table's identity;
/// the table's decline (the graph untouched) when it declined.
pub(super) fn insert_with_table(
    graph: &mut IntersectionGraph,
    bodies: &[&BRep],
    pairs: &[PairRecords],
    tolerance: &Tolerance,
) -> Result<(), String> {
    let linear = tolerance.linear();
    let snap = tolerance.linear_reach();
    let mut records: Vec<Vec<IntersectionRecord>> =
        pairs.iter().map(|p| p.records.clone()).collect();
    let mut over = table(bodies, pairs, &records, linear);
    // A closed record whose closure no other entity needs closes at one
    // of its paves, and the table is rebuilt over the moved records (as
    // the two-operand identity does, `cellular::vertex_identity`).
    let moves = over.table.closure_moves(&over.records);
    if moves.iter().any(Option::is_some) {
        for (p, list) in records.iter_mut().enumerate() {
            for (record, mv) in list.iter_mut().zip(over.pair_slice(p, &moves)) {
                let moved = mv.and_then(|m| {
                    crate::cellular::record_rotation::rotate_closed_record_at(record, m.s, m.at)
                });
                if let Some(moved) = moved {
                    *record = moved;
                }
            }
        }
        over = table(bodies, pairs, &records, linear);
    }
    let Some(ends) = over.table.record_ends(over.records.len()) else {
        return Err(match over.table.resolution.as_ref() {
            Err(decline) => format!("vertex table declined: {decline:?}"),
            Ok(_) => "vertex table left a record end without a vertex".to_string(),
        });
    };
    let anchors = over.vertex_anchors(bodies.len());
    for (k, body) in bodies.iter().enumerate() {
        crate::merge::graph_build::insert_operand_topology_scoped(
            graph,
            body,
            Operand::from_index(k),
            snap,
            None,
            anchors.get(k),
        );
    }
    let breps = Some((bodies, linear));
    crate::merge::graph_paves::split_operand_edges_at_hits(
        graph,
        &over.table.hit_edge_paves(),
        snap,
        breps,
    );
    for (p, pair) in pairs.iter().enumerate() {
        let [i, j] = pair.bodies;
        crate::merge::graph_intersect::insert_pair_curves(
            graph,
            &records[p],
            snap,
            Some(over.pair_slice(p, &ends)),
            [Operand::from_index(i), Operand::from_index(j)],
        );
    }
    crate::cellular::vertex_reach::record_node_zones(
        graph,
        bodies,
        &over.table.vertex_reaches(&over.records),
        snap,
    );
    crate::merge::graph_paves::split_operand_edges_at_paves(
        graph,
        &over.table.operand_edge_paves(),
        snap,
        breps,
    );
    crate::merge::graph_split_shared::complete_dead_end_cuts(graph, snap, breps);
    Ok(())
}

/// The table over `bodies` with each pair's `records`.
fn table(
    bodies: &[&BRep],
    pairs: &[PairRecords],
    records: &[Vec<IntersectionRecord>],
    linear: f64,
) -> TableOver {
    let hits: Vec<_> = pairs
        .iter()
        .zip(records)
        .map(|(p, r)| {
            let [i, j] = p.bodies;
            crate::tolerance_zone::candidates::interfering_hits(
                (bodies[i], bodies[j]),
                &p.ix,
                r,
                linear,
            )
        })
        .collect();
    let interferences: Vec<PairInterference<'_>> = pairs
        .iter()
        .zip(records)
        .zip(&hits)
        .map(|((p, r), h)| PairInterference {
            bodies: p.bodies,
            hits: h,
            contacts: &p.ix.contacts,
            records: r,
        })
        .collect();
    build_over(bodies, &interferences, linear)
}
