//! One vertex table over N bodies: the partition's (W4, one identity
//! authority; foundations-completion "W4 design").
//!
//! Each overlapping body pair contributes its candidates as a
//! two-operand boolean does (operand vertices, edge-face hits, record
//! ends, contacts), relabelled onto the bodies' own indices and one
//! record list. The records of every pair then meet together
//! (`meetings_candidates::meeting_candidates` over the view, records sharing a face
//! of one body), so a record of (A, B) crossing a record of (A, C) on a
//! face of A is a meeting candidate resolved with every other: where
//! three bodies' surfaces meet is one vertex by the table's rules, not
//! the graph's after-the-fact crossing split (`partition/crossings.rs`).

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::geometry::Point3;
use popkern_core::topology::{BRep, VertexHandle};

use super::candidates::{CandidateVertex, Incidence, SourceKind, collect_pair_candidates};
use super::operands::Operands;
use super::resolve::{ResolutionContext, ResolutionOptions, resolve};
use super::table::VertexTable;
use crate::intersect::IntersectionRecord;
use crate::intersect_edge_face::EdgeFaceHit;
use crate::parallel::ff_parallel::ff_parallel_contacts::FaceContact;

/// One body pair's interferences.
pub(crate) struct PairInterference<'a> {
    /// The pair's bodies: its records' `face_a` on the first.
    pub bodies: [usize; 2],
    /// Its interfering edge-face hits (`candidates::interfering_hits`).
    pub hits: &'a [EdgeFaceHit],
    /// Its faces touching at isolated points.
    pub contacts: &'a [FaceContact],
    /// Its records, as its graph inserts them.
    pub records: &'a [IntersectionRecord],
}

/// The table over `bodies` and the record list it indexes: every pair's
/// records in pair order.
pub(crate) struct TableOver {
    /// The table.
    pub table: VertexTable,
    /// Every pair's records, in pair order.
    pub records: Vec<IntersectionRecord>,
    /// The first record of each pair in `records`.
    pub first: Vec<usize>,
}

/// Build the table over `bodies` from each pair's interferences.
pub(crate) fn build_over(
    bodies: &[&BRep],
    interferences: &[PairInterference<'_>],
    linear: f64,
) -> TableOver {
    let cap = super::table::GROWTH_CAP_FACTOR * linear;
    let mut records = Vec::new();
    let mut pairs = Vec::new();
    let mut first = Vec::new();
    let mut cands: Vec<CandidateVertex> = Vec::new();
    let n = bodies.len();
    for p in interferences {
        let [i, j] = p.bodies;
        let base = records.len();
        first.push(base);
        let local = collect_pair_candidates(
            (bodies[i], bodies[j]),
            (p.hits, p.contacts),
            p.records,
            (linear, cap),
            false,
        );
        let code = i * n + j - 1;
        cands.extend(local.into_iter().map(|c| relabel(c, [i, j], base, code)));
        records.extend(p.records.iter().cloned());
        pairs.extend(std::iter::repeat_n([i, j], p.records.len()));
    }
    let ops = Operands::over(bodies, &pairs);
    cands.extend(super::meetings_candidates::meeting_candidates(
        ops, &records, linear,
    ));
    merge_shared_operand_vertices(&mut cands);
    super::incidence::add_interior_incidences(&mut cands, ops, &records, linear);
    super::incidence::add_crossing_zones(&mut cands, ops, cap);
    let ctx = ResolutionContext {
        operands: ops,
        records: &records,
    };
    let mut resolution = resolve(
        &cands,
        &ctx,
        ResolutionOptions {
            growth_cap: cap,
            exact_limit: super::table::EXACT_PARTITION_LIMIT,
            search_budget: super::partition::BUDGETED_SEARCH_VISITS,
        },
    );
    if let Ok(res) = &mut resolution {
        super::anchor::anchor_on_most_edges(&cands, ops, linear, res);
    }
    if let Ok(res) = &resolution
        && popkern_core::trace::trace_enabled("arrangement")
    {
        super::table::trace_meeting_groups(&cands, res);
    }
    TableOver {
        table: VertexTable { cands, resolution },
        records,
        first,
    }
}

/// An operand vertex near the interferences of several pairs is one
/// candidate: its key names the body and the vertex. Only operand
/// vertices merge: two records of one face pair leaving one point share
/// a record-end key (the faces and the position), and each record needs
/// its own end (merged, one record had no end and the table declined
/// to the graph's identity).
fn merge_shared_operand_vertices(cands: &mut Vec<CandidateVertex>) {
    cands.sort_by_key(|c| c.key);
    cands.dedup_by(|a, b| a.source == SourceKind::OperandVertex && a.key == b.key);
}

/// A pair's candidate on the bodies' own indices: operand 0 is body
/// `i`, operand 1 body `j`, record `r` the list's `base + r`, and the
/// key's operand slot the body (an operand vertex, a hit's edge) or the
/// pair's `code` (a record end, a contact).
fn relabel(
    mut c: CandidateVertex,
    [i, j]: [usize; 2],
    base: usize,
    code: usize,
) -> CandidateVertex {
    let body = |o: usize| if o == 0 { i } else { j };
    for inc in &mut c.incidence {
        match inc {
            Incidence::Vertex { operand, .. }
            | Incidence::Edge { operand, .. }
            | Incidence::Face { operand, .. } => *operand = body(*operand),
            Incidence::Record { record, .. } => *record += base,
        }
    }
    c.key.1 = match c.source {
        SourceKind::OperandVertex | SourceKind::EdgeFaceHit => body(c.key.1),
        SourceKind::RecordEndpoint | SourceKind::Contact => code,
        SourceKind::RecordMeeting => c.key.1 + base,
    };
    c
}

impl TableOver {
    /// Where each body's vertices the table holds sit (as
    /// `VertexTable::operand_vertex_anchors`, per body).
    pub(crate) fn vertex_anchors(&self, bodies: usize) -> Vec<HashMap<VertexHandle, Point3>> {
        let mut out = vec![HashMap::default(); bodies];
        let Ok(res) = self.table.resolution.as_ref() else {
            return out;
        };
        for (i, c) in self.table.cands.iter().enumerate() {
            for inc in &c.incidence {
                if let &Incidence::Vertex { operand, vertex } = inc
                    && let Some(map) = out.get_mut(operand)
                {
                    map.insert(
                        vertex,
                        self.table.cands[res.groups[res.group_of[i]].anchor].position,
                    );
                }
            }
        }
        out
    }

    /// Pair `p`'s records' slice of a list indexed as `records`.
    pub(crate) fn pair_slice<'s, T>(&self, p: usize, list: &'s [T]) -> &'s [T] {
        let start = self.first[p];
        let end = self.first.get(p + 1).copied().unwrap_or(self.records.len());
        &list[start..end]
    }
}

#[cfg(test)]
#[path = "table_over_tests.rs"]
mod tests;
