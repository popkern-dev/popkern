//! A boolean's candidate-vertex table: its candidates, their interior
//! incidences and crossing zones, and their resolution, built once for
//! the shadow comparison and for graph node identity.

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::geometry::Point3;
use popkern_core::topology::{BRep, EdgeHandle, VertexHandle};

use super::candidates::{CandidateVertex, Incidence, SourceKind, collect_candidates};
use super::contact_candidates::Rest;
use super::resolve::{
    Resolution, ResolutionContext, ResolutionDecline, ResolutionOptions, resolve,
};
use crate::intersect::IntersectionRecord;
use crate::intersect_edge_face::EdgeFaceHit;
use crate::parallel::ff_parallel::ff_parallel_contacts::FaceContact;

/// Multiple of the linear tolerance a vertex may grow to without a
/// crossing angle explaining it: the graph's own record-end adoption
/// radius, so the table never identifies what the graph would not.
pub(super) const GROWTH_CAP_FACTOR: f64 = 20.0;

/// The largest component searched exactly for its fewest vertices
/// (plan §4.3a: components are small in practice; the search over 12
/// candidates visits at most the Bell number B₁₂ ≈ 4.2e6 partitions,
/// pruned by the best found and the lower bound).
pub(super) const EXACT_PARTITION_LIMIT: usize = 12;

/// Where a record's vertices lie, as the table decided them.
#[derive(Debug, Clone)]
pub(crate) struct RecordEnds {
    /// The start's vertex: the anchor of the group it resolved into.
    pub start: Point3,
    /// The end's vertex.
    pub end: Point3,
    /// The larger of the two vertices' tolerances: what decides a
    /// record whose ends share a node (`consequences::collapse_of`).
    pub tolerance: f64,
    /// The record's T-junctions: each group holding an interior
    /// incidence on the record, as (record parameter, the group's
    /// anchor), by parameter. The record's edge is split there at
    /// insertion (a pave on the record, plan §4.3).
    pub paves: Vec<(f64, Point3)>,
}

/// A record, or a piece of one, lying along an operand edge or a piece
/// of it between two resolved vertices: a common block (plan §4.3a,
/// from E-E compatibility). One edge of the result: the graph keeps
/// the record's piece and drops the edge's from the face both lie on.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RecordEdgeBlock {
    /// The record.
    pub record: usize,
    /// The edge's operand (0 = A).
    pub operand: usize,
    /// The edge.
    pub edge: EdgeHandle,
    /// The two vertices the block runs between, as their anchors.
    pub ends: [Point3; 2],
}

/// The candidates and their resolution.
pub(crate) struct VertexTable {
    /// The candidates, sorted by key.
    pub cands: Vec<CandidateVertex>,
    /// Their resolution.
    pub resolution: Result<Resolution, ResolutionDecline>,
}

/// Build the table of a boolean between `a` and `b` whose graph inserts
/// `records`, with `hits` its interfering edge-face hits
/// (`candidates::interfering_hits`) and `contacts` the faces touching at
/// isolated points.
pub(crate) fn build(
    (a, b): (&BRep, &BRep),
    (hits, contacts): (&[EdgeFaceHit], &[FaceContact]),
    records: &[IntersectionRecord],
    linear: f64,
) -> VertexTable {
    let cap = GROWTH_CAP_FACTOR * linear;
    let mut cands = collect_candidates(a, b, (hits, contacts), records, linear, cap);
    let ops = super::operands::Operands::two([a, b]);
    super::incidence::add_interior_incidences(&mut cands, ops, records, linear);
    super::incidence::add_crossing_zones(&mut cands, ops, cap);
    let ctx = ResolutionContext {
        operands: ops,
        records,
    };
    let mut resolution = resolve(
        &cands,
        &ctx,
        ResolutionOptions {
            growth_cap: cap,
            exact_limit: EXACT_PARTITION_LIMIT,
            search_budget: super::partition::BUDGETED_SEARCH_VISITS,
        },
    );
    if let Ok(res) = &mut resolution {
        super::anchor::anchor_on_most_edges(&cands, ops, linear, res);
    }
    if resolution.is_err() {
        emit_decline_artifact(&cands, &resolution, records);
    }
    if let Ok(res) = &resolution
        && popkern_core::trace::trace_enabled("arrangement")
    {
        trace_meeting_groups(&cands, res);
    }
    VertexTable { cands, resolution }
}

/// Each record meeting's group: its anchor and every member's source
/// and position (the `arrangement` trace topic).
pub(super) fn trace_meeting_groups(cands: &[CandidateVertex], res: &Resolution) {
    for (i, c) in cands.iter().enumerate() {
        if c.source != SourceKind::RecordMeeting {
            continue;
        }
        let g = &res.groups[res.group_of[i]];
        let members: Vec<String> = g
            .members
            .iter()
            .map(|&m| format!("{:?}@{:?}", cands[m].source, cands[m].position))
            .collect();
        eprintln!(
            "  [arrangement] meeting {i} at {:?} in group of {}: {}",
            c.position,
            members.len(),
            members.join(", ")
        );
        for (k, o) in cands.iter().enumerate() {
            let d = o.position.distance_to(&c.position);
            if res.group_of[k] != res.group_of[i] && d <= c.zone.max(1e-4) {
                eprintln!(
                    "    nearby in another group: {:?} at {d:.2e}, radius {:.1e}, zone {:.1e}",
                    o.source, o.radius, o.zone
                );
                for (p, q, why) in &res.separations {
                    if (*p == i || *q == i || *p == k || *q == k) && p != q {
                        eprintln!("      separation {p} {q}: {why:?}");
                    }
                }
            }
        }
    }
}

/// With `POPKERN_COMPLEX_ARTIFACT=<dir>`, write a declined resolution's
/// candidates and decline to `<dir>` as JSON (`resolution_record`), so
/// the decline can be inspected without rerunning the boolean.
fn emit_decline_artifact(
    cands: &[CandidateVertex],
    resolution: &Result<Resolution, ResolutionDecline>,
    records: &[IntersectionRecord],
) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static SEQUENCE: AtomicUsize = AtomicUsize::new(0);
    let Some(dir) = std::env::var_os("POPKERN_COMPLEX_ARTIFACT") else {
        return;
    };
    let n = SEQUENCE.fetch_add(1, Ordering::Relaxed);
    let path = std::path::Path::new(&dir).join(format!(
        "vertex-table-decline-{}-{n}.json",
        std::process::id()
    ));
    let body = super::resolution_record::resolution_json(cands, resolution, records, &[]);
    if std::fs::write(&path, body.to_string()).is_ok() {
        eprintln!("[vertex table] decline artifact: {}", path.display());
    }
}

impl VertexTable {
    /// The touches the result must show: each group holding a surface
    /// contact candidate, or an edge-face hit of an edge resting on its
    /// face (on one side of it either way, `hit_rests_on_face`; at its
    /// end, only with no record incidence), as its touch. The contact reading gives a copy
    /// of the result a vertex there on every face and edge holding it
    /// (tangency design §4.8, W3b); a hit on a record is that record's
    /// end or pave. Empty when the resolution declined.
    pub(crate) fn isolated_contacts(&self, operands: (&BRep, &BRep), linear: f64) -> Vec<Point3> {
        let Ok(res) = self.resolution.as_ref() else {
            return Vec::new();
        };
        let mut out: Vec<Point3> = Vec::new();
        for g in &res.groups {
            let members = || g.members.iter().map(|&m| &self.cands[m]);
            let rests = |c: &CandidateVertex| match c.source {
                SourceKind::EdgeFaceHit => {
                    super::contact_candidates::hit_rests_on_face(operands, c, linear)
                }
                _ => None,
            };
            // A surface contact is the touch whatever records its group
            // holds: a marcher's degenerate record ending at a tangent
            // touch (later dropped as a seam's duplicate) left the face it
            // rested on without a vertex there. The reading copy's marking
            // adds a vertex only where two entities hold the point without
            // sharing one, so a record's own vertex there makes nothing.
            // So is an edge resting inside its span: dipping through the
            // face by less than the reach it bounds records with it, a
            // lens no thicker than the tolerance, and the arrangement
            // drops both (a cutter's rim 5e-7 through a cap left the
            // cavity's rim on the cap unsaid, tier scene 3708, PK-1408).
            // Another hit on a record is that record's end or pave.
            let contact = members().any(|c| c.source == SourceKind::Contact);
            let on_record = members()
                .flat_map(|c| &c.incidence)
                .any(|i| matches!(i, Incidence::Record { .. }));
            let rest = |c: &CandidateVertex| match rests(c) {
                Some(Rest::Inside) => true,
                Some(Rest::End) => !on_record,
                None => false,
            };
            if !(contact || members().any(rest)) {
                continue;
            }
            // At the group's surface contact when it has one: found by
            // Newton on the gap's gradient, it is the touch, where an
            // edge's tangent touch hit is placed only within its zone
            // along the edge (a cylinder's seam 1e-5 from a touch rests
            // on the other face within the tolerance, and anchored the
            // group 1e-5 off the touch).
            let at = members()
                .find(|c| c.source == SourceKind::Contact)
                .map_or(self.cands[g.anchor].position, |c| c.position);
            out.push(at);
        }
        out
    }

    /// Each record's end vertices: the anchors of the groups its ends
    /// resolved into.
    ///
    /// # Errors
    ///
    /// The resolution's decline, or a record end no candidate stands for.
    pub(crate) fn record_ends(&self, records: usize) -> Result<Vec<RecordEnds>, ResolutionDecline> {
        let res = self.resolution.as_ref().map_err(Clone::clone)?;
        self.ends_in(res, records)
            .ok_or(ResolutionDecline::EndWithoutVertex)
    }

    fn ends_in(&self, res: &Resolution, records: usize) -> Option<Vec<RecordEnds>> {
        let mut ends: Vec<[Option<(Point3, f64)>; 2]> = vec![[None; 2]; records];
        for (i, c) in self.cands.iter().enumerate() {
            if c.source != SourceKind::RecordEndpoint {
                continue;
            }
            let Some(&Incidence::Record {
                record,
                end: Some(end),
                ..
            }) = c.incidence.first()
            else {
                continue;
            };
            let group = &res.groups[res.group_of[i]];
            let anchor = self.cands[group.anchor].position;
            *ends.get_mut(record)?.get_mut(usize::from(end))? = Some((anchor, group.tolerance));
        }
        let mut paves = self.record_paves(res, records);
        ends.into_iter()
            .zip(paves.iter_mut())
            .map(|([s, e], paves)| {
                let ((start, ts), (end, te)) = (s?, e?);
                Some(RecordEnds {
                    start,
                    end,
                    tolerance: ts.max(te),
                    paves: std::mem::take(paves),
                })
            })
            .collect()
    }

    /// Each record's interior paves, one per group however many of its
    /// candidates fall on the record, at the parameter of the first. A
    /// group holding one of the record's own ends is that end, not a
    /// pave.
    fn record_paves(&self, res: &Resolution, records: usize) -> Vec<Vec<(f64, Point3)>> {
        let mut seen = std::collections::BTreeSet::new();
        for (record, ends) in super::consequences::record_end_candidates(&self.cands, records)
            .into_iter()
            .enumerate()
        {
            for c in ends.into_iter().flatten() {
                seen.insert((record, res.group_of[c]));
            }
        }
        let mut paves: Vec<Vec<(f64, Point3)>> = vec![Vec::new(); records];
        for (i, c) in self.cands.iter().enumerate() {
            let group = res.group_of[i];
            let anchor = self.cands[res.groups[group].anchor].position;
            let interior = |record: usize| {
                c.incidence.iter().filter_map(move |inc| match *inc {
                    Incidence::Record {
                        record: r,
                        s,
                        end: None,
                    } if r == record => Some(s),
                    _ => None,
                })
            };
            for inc in &c.incidence {
                let &Incidence::Record {
                    record, end: None, ..
                } = inc
                else {
                    continue;
                };
                if record >= records || !seen.insert((record, group)) {
                    continue;
                }
                // A record meeting itself (a figure eight) passes the
                // vertex twice: a pave at each of its parameters there.
                paves[record].extend(interior(record).map(|s| (s, anchor)));
            }
        }
        for p in &mut paves {
            p.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        paves
    }

    /// Where each operand vertex the table holds sits: the anchor of
    /// its group, per operand. Two operands' vertices in one group
    /// share its node (the operand-vertex identity, plan §4.3a), the
    /// lower operand's vertex anchoring it. Empty when the resolution
    /// declined.
    pub(crate) fn operand_vertex_anchors(&self) -> [HashMap<VertexHandle, Point3>; 2] {
        let mut out = [HashMap::default(), HashMap::default()];
        let Ok(res) = self.resolution.as_ref() else {
            return out;
        };
        for (i, c) in self.cands.iter().enumerate() {
            for inc in &c.incidence {
                if let &Incidence::Vertex { operand, vertex } = inc
                    && let Some(map) = out.get_mut(operand)
                {
                    let anchor = self.cands[res.groups[res.group_of[i]].anchor].position;
                    map.insert(vertex, anchor);
                }
            }
        }
        out
    }

    /// Each vertex the resolution decided: its group's anchor and the
    /// tolerance it grew to (the reach its members lie within), widened to
    /// the feet of the records split at its members. A candidate lies on
    /// a record's interior within its radius, the precise reach and the
    /// record's fit deviation, and the record is split at its foot: the
    /// piece's end lies that far from the vertex at the anchor (a cylinder
    /// x cone record split at a seam hit 1.14e-6 beside it, the shell read
    /// open against the bare tolerance; the generated corpus's cylinder x
    /// cone crossings). Empty when the resolution declined.
    pub(crate) fn vertex_reaches(&self, records: &[IntersectionRecord]) -> Vec<(Point3, f64)> {
        use popkern_core::geometry::curve::CurveEval as _;
        self.resolution.as_ref().map_or_else(
            |_| Vec::new(),
            |res| {
                res.groups
                    .iter()
                    .map(|g| {
                        let anchor = self.cands[g.anchor].position;
                        let feet = g
                            .members
                            .iter()
                            .flat_map(|&m| self.cands[m].incidence.iter())
                            .filter_map(|i| match i {
                                Incidence::Record {
                                    record,
                                    s,
                                    end: None,
                                } => records
                                    .get(*record)
                                    .map(|r| r.curve.curve_3d.point_at(*s).distance_to(&anchor)),
                                _ => None,
                            })
                            .fold(0.0_f64, f64::max);
                        (anchor, g.tolerance.max(feet))
                    })
                    .collect()
            },
        )
    }

    /// Every operand edge a record node lies on mid-span: (operand,
    /// edge, the group's anchor) for each group holding a record
    /// incidence (an end, or a pave the record is split at) and an
    /// incidence on the edge, one per group and edge. The edge is split
    /// there (a pave on the operand edge, plan §4.3).
    pub(crate) fn operand_edge_paves(&self) -> Vec<(usize, EdgeHandle, Point3)> {
        let Ok(res) = self.resolution.as_ref() else {
            return Vec::new();
        };
        let record_groups: std::collections::BTreeSet<usize> = (0..self.cands.len())
            .filter(|&i| {
                self.cands[i]
                    .incidence
                    .iter()
                    .any(|inc| matches!(inc, Incidence::Record { .. }))
            })
            .map(|i| res.group_of[i])
            .collect();
        let mut seen = std::collections::BTreeSet::new();
        let mut out = Vec::new();
        for (i, c) in self.cands.iter().enumerate() {
            let group = res.group_of[i];
            if !record_groups.contains(&group) {
                continue;
            }
            for inc in &c.incidence {
                if let &Incidence::Edge { operand, edge, .. } = inc
                    && seen.insert((group, operand, edge))
                {
                    out.push((operand, edge, self.cands[res.groups[group].anchor].position));
                }
            }
        }
        out
    }

    /// Where each edge-face hit splits the operand edges it lies on:
    /// (operand, edge, its group's anchor, the hit's own place), one per
    /// group and edge. The graph splits the edge at the anchor where that
    /// lies within its snap of the edge (the vertex every other entity of
    /// the group takes), else at the hit's own place: a hit split at its
    /// own place one rounding off the anchor left two nodes for one
    /// vertex, and the walk found no loop successor. Empty when the
    /// resolution declined.
    pub(crate) fn hit_edge_paves(&self) -> Vec<(usize, EdgeHandle, Point3, Point3)> {
        self.resolution.as_ref().map_or_else(
            |_| Vec::new(),
            |res| super::anchor::hit_edge_paves(&self.cands, res),
        )
    }

    /// Every common block of a record with an operand edge: whole
    /// records lying along an edge (`common_blocks`) and record pieces
    /// along pieces of an edge (`pave_blocks`). Empty when the
    /// resolution declined.
    pub(crate) fn record_edge_blocks(
        &self,
        operands: super::operands::Operands<'_>,
        records: &[IntersectionRecord],
        linear: f64,
    ) -> Vec<RecordEdgeBlock> {
        use super::pave_blocks::BlockOwner;
        let Ok(res) = self.resolution.as_ref() else {
            return Vec::new();
        };
        let anchor = |g: usize| self.cands[res.groups[g].anchor].position;
        let mut out = Vec::new();
        let ends = super::consequences::record_end_candidates(&self.cands, records.len());
        for (record, operand, edge) in
            super::common_blocks::common_block_records(&self.cands, res, operands, records, linear)
        {
            if let [Some(s), Some(e)] = ends[record] {
                out.push(RecordEdgeBlock {
                    record,
                    operand,
                    edge,
                    ends: [anchor(res.group_of[s]), anchor(res.group_of[e])],
                });
            }
        }
        let blocks = super::pave_blocks::pave_blocks(&self.cands, res, operands, records, linear);
        for (i, j) in super::pave_blocks::common_block_pairs(&blocks, res, operands, records) {
            let (p, q) = (&blocks[i], &blocks[j]);
            let (record, operand, bits) = match (p.owner, q.owner) {
                (BlockOwner::Record(r), BlockOwner::Edge(o, e))
                | (BlockOwner::Edge(o, e), BlockOwner::Record(r)) => (r, o, e),
                _ => continue,
            };
            // Paired blocks join the same two vertices.
            let [Some(ga), Some(gb)] = p.ends else {
                continue;
            };
            let Some(edge) = operands[operand]
                .edges
                .keys()
                .find(|eh| slotmap::Key::data(eh).as_ffi() == bits)
            else {
                continue;
            };
            out.push(RecordEdgeBlock {
                record,
                operand,
                edge,
                ends: [anchor(ga), anchor(gb)],
            });
        }
        out
    }
}
