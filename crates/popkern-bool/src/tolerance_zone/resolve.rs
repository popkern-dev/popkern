//! Candidate resolution (plan §4.3a): how many real vertices each group
//! of nearby candidates becomes, with the reason recorded.
//!
//! **Components.** Candidates are linked when their tolerance balls
//! overlap (distance below the sum of the radii); a sweep over x keeps
//! that O(n log n) plus the overlapping pairs.
//!
//! **Compatibility.** Two candidates may not be one vertex when that
//! would identify points the operands keep apart:
//! - two distinct vertices of one operand (a valid operand's vertices
//!   are distinct by construction);
//! - two points on one edge, or on one record, separated along it by
//!   more than the sum of their zones (arc length, not chord: an edge
//!   curling back near itself keeps both points; the zone is the radius
//!   elongated along a shallow crossing, `incidence::add_crossing_zones`);
//! - two points on two records of one face pair, one in its record's
//!   interior: two branches passing close, where the SSI saw no branch
//!   point (`branches`);
//! - two points on one face on opposite sides of a boundary edge of it
//!   (`face_side`);
//! - two points on one face separated along it, after period
//!   correction, by more than their zones (`face_path`);
//! - a point joining a vertex across another vertex's point of a
//!   record they share, which would reverse the record's order
//!   (`record_order`).
//!
//! Incompatibility is a hard constraint; proximity never overrides it.
//!
//! **Partition.** Within a component, in canonical order (lowest
//! dimension first, so a group containing an operand vertex is anchored
//! at it), each candidate joins the first group it is compatible with
//! whose members' balls it overlaps and whose grown tolerance stays
//! within the cap; otherwise it starts a group. The vertex sits at its
//! anchor's position, never a midpoint. Its tolerance grows to cover
//! every member's ball (Jackson §3.3), recorded, up to the cap or the
//! two candidates' zones, whichever is larger (growth a shallow crossing
//! explains); a candidate that only that bound kept out of a group it
//! touches is `ToleranceGrowthExceeded`:
//! a chain of points each within tolerance of the next never silently
//! becomes one vertex. A component the pass cannot prove minimal is
//! searched exactly, or declined when too large (`partition`).

use popkern_core::geometry::curve::CurveEval;

use super::candidates::{CandidateVertex, Incidence};
use crate::intersect::IntersectionRecord;

/// Why two candidates of one component stay distinct vertices.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Incompatibility {
    /// Both are vertices of one operand.
    DistinctOperandVertices,
    /// Both lie on one operand edge, `arc` apart along it.
    SeparatedAlongEdge {
        /// Arc length between them.
        arc: f64,
    },
    /// Both lie on one record, `arc` apart along it.
    SeparatedAlongRecord {
        /// Arc length between them.
        arc: f64,
    },
    /// Both lie on one face, on opposite sides of a boundary edge of it
    /// (`face_side`).
    OppositeFaceSides,
    /// Both lie on one face, `length` apart along it (`face_path`).
    SeparatedAlongFace {
        /// Surface length between them.
        length: f64,
    },
    /// Joining them would put another vertex's point of `record`
    /// between two points of one vertex (`record_order`).
    OutOfRecordOrder {
        /// The record.
        record: usize,
    },
}

/// One resolved vertex.
#[derive(Debug, Clone)]
pub(crate) struct VertexGroup {
    /// The candidate it is anchored at (its position is the vertex's).
    pub anchor: usize,
    /// Every member, the anchor first.
    pub members: Vec<usize>,
    /// The vertex tolerance: the anchor's radius grown to cover every
    /// member's ball.
    pub tolerance: f64,
}

/// A resolution that cannot commit its vertices.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ResolutionDecline {
    /// A candidate touches a group only the growth cap keeps it out of.
    #[error(
        "candidate {candidate} joins vertex {group} only at a tolerance of {needed:e} m, past {cap:e} m"
    )]
    ToleranceGrowthExceeded {
        /// The group.
        group: usize,
        /// The candidate.
        candidate: usize,
        /// The tolerance the group would need.
        needed: f64,
        /// The cap.
        cap: f64,
    },
    /// A component too large to search exactly whose canonical-order
    /// partition has more vertices than its lower bound: it may not be
    /// the fewest, and the table never guesses (`partition`).
    #[error(
        "{} candidates make {vertices} vertices and perhaps as few as {lower_bound}",
        members.len()
    )]
    CandidateResolutionAmbiguous {
        /// The component's index in canonical order.
        component: usize,
        /// Its candidates.
        members: Vec<usize>,
        /// The vertices the canonical-order pass made.
        vertices: usize,
        /// The largest set of mutually incompatible candidates.
        lower_bound: usize,
    },
    /// Every vertex was decided and a record's end lies on none.
    #[error("the end of an intersection curve lies on no vertex")]
    EndWithoutVertex,
}

/// Resolution parameters.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ResolutionOptions {
    /// The largest vertex tolerance a group may grow to.
    pub growth_cap: f64,
    /// The largest component searched exactly for its fewest vertices.
    pub exact_limit: usize,
    /// The visits a search of a larger component may make before it
    /// declines (`partition::BUDGETED_SEARCH_VISITS` in production).
    pub search_budget: usize,
}

impl ResolutionOptions {
    /// How large the vertex `members` have made about `anchor` may become
    /// by `joining` it: the cap, or the zones' overlap where the crossing
    /// angles explain more. A ball that was already larger than the cap (a
    /// vertex stamped so by its body) is no growth, and the cap bounds what
    /// is added to it.
    pub(crate) fn allowed(
        &self,
        cands: &[CandidateVertex],
        anchor: usize,
        members: &[usize],
        joining: usize,
    ) -> f64 {
        let carried = members
            .iter()
            .fold(cands[joining].radius, |r, &m| r.max(cands[m].radius));
        let growth = if carried > self.growth_cap {
            carried + self.growth_cap
        } else {
            self.growth_cap
        };
        growth.max(cands[anchor].zone + cands[joining].zone)
    }
}

/// The committed vertex table.
#[derive(Debug, Clone, Default)]
pub(crate) struct Resolution {
    /// The vertices.
    pub groups: Vec<VertexGroup>,
    /// Each candidate's group.
    pub group_of: Vec<usize>,
    /// Proximity components with more than one candidate.
    pub components: usize,
    /// Pairs of one component kept apart, with the rule that did it.
    pub separations: Vec<(usize, usize, Incompatibility)>,
    /// Candidates that started a vertex inside another vertex's span
    /// along a record, as (group, candidate, record): an order the
    /// canonical-order partition could not keep (`record_order`).
    pub order_conflicts: Vec<(usize, usize, usize)>,
    /// Components the exact search re-partitioned (`partition`).
    pub exact_partitions: usize,
}

/// The operands and records the candidates' incidences refer to.
pub(crate) struct ResolutionContext<'a> {
    /// The bodies, and each record's pair of them.
    pub operands: super::operands::Operands<'a>,
    /// The records, indexed as the candidates' `Record` incidences.
    pub records: &'a [IntersectionRecord],
}

use super::resolve_record::{near_on_record, separation};

pub(super) fn incompatibility(
    ctx: &ResolutionContext<'_>,
    p: &CandidateVertex,
    q: &CandidateVertex,
) -> Option<Incompatibility> {
    for ip in &p.incidence {
        for iq in &q.incidence {
            match (*ip, *iq) {
                (
                    Incidence::Vertex {
                        operand: oa,
                        vertex: va,
                    },
                    Incidence::Vertex {
                        operand: ob,
                        vertex: vb,
                    },
                ) if oa == ob && va != vb => {
                    return Some(Incompatibility::DistinctOperandVertices);
                }
                (
                    Incidence::Edge {
                        operand: oa,
                        edge: ea,
                        t: ta,
                    },
                    Incidence::Edge {
                        operand: ob,
                        edge: eb,
                        t: tb,
                    },
                ) if oa == ob && ea == eb => {
                    let Some(c) = ctx.operands[oa]
                        .edges
                        .get(ea)
                        .and_then(|e| e.curve.as_ref())
                    else {
                        continue;
                    };
                    let range = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
                    let arc = separation(
                        |t| c.geometry.point_at(t),
                        range,
                        (ta, tb),
                        p.radius + q.radius,
                    );
                    if arc > p.zone + q.zone {
                        return Some(Incompatibility::SeparatedAlongEdge { arc });
                    }
                }
                (
                    Incidence::Record {
                        record: ra, s: sa, ..
                    },
                    Incidence::Record {
                        record: rb, s: sb, ..
                    },
                ) if ra == rb => {
                    let Some(r) = ctx.records.get(ra) else {
                        continue;
                    };
                    let curve = &r.curve.curve_3d;
                    let arc = separation(
                        |s| curve.point_at(s),
                        curve.parameter_range(),
                        (sa, sb),
                        p.radius + q.radius,
                    );
                    // A record meeting itself puts one candidate at two
                    // of its parameters: separated only if every pair
                    // of the two candidates' parameters on it is.
                    if arc > p.zone + q.zone && !near_on_record(ctx, p, q, ra) {
                        return Some(Incompatibility::SeparatedAlongRecord { arc });
                    }
                }
                _ => {}
            }
        }
    }
    if let Some(length) = super::face_path::separation_along_face(ctx.operands, p, q) {
        return Some(Incompatibility::SeparatedAlongFace { length });
    }
    super::face_side::opposite_sides(ctx.operands, p, q)
        .then_some(Incompatibility::OppositeFaceSides)
}

/// Disjoint-set forest.
struct Forest(Vec<usize>);

impl Forest {
    fn find(&mut self, mut x: usize) -> usize {
        while self.0[x] != x {
            self.0[x] = self.0[self.0[x]];
            x = self.0[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
            self.0[hi] = lo;
        }
    }
}

/// Whether two candidates' tolerance zones overlap: their balls, or,
/// when both lie on one operand edge, their reaches along it.
pub(super) fn linked(p: &CandidateVertex, q: &CandidateVertex) -> bool {
    let d = p.position.distance_to(&q.position);
    if d < p.radius + q.radius {
        return true;
    }
    d < p.zone + q.zone
        && p.incidence.iter().any(|ip| {
            q.incidence.iter().any(|iq| {
                matches!(
                    (ip, iq),
                    (
                        Incidence::Edge { operand: oa, edge: ea, .. },
                        Incidence::Edge { operand: ob, edge: eb, .. },
                    ) if oa == ob && ea == eb
                )
            })
        })
}

/// Proximity components: candidates whose zones overlap, transitively.
/// Each component lists its members in candidate order.
fn components(cands: &[CandidateVertex]) -> Vec<Vec<usize>> {
    let n = cands.len();
    let mut by_x: Vec<usize> = (0..n).collect();
    by_x.sort_by(|&i, &j| cands[i].position.x.total_cmp(&cands[j].position.x));
    let r_max = cands.iter().map(|c| c.zone).fold(0.0_f64, f64::max);
    let mut forest = Forest((0..n).collect());
    for (k, &i) in by_x.iter().enumerate() {
        let ci = &cands[i];
        for &j in &by_x[k + 1..] {
            let cj = &cands[j];
            if cj.position.x - ci.position.x > ci.zone + r_max {
                break;
            }
            if linked(ci, cj) {
                forest.union(i, j);
            }
        }
    }
    let mut out: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for i in 0..n {
        let root = forest.find(i);
        out.entry(root).or_default().push(i);
    }
    out.into_values().collect()
}

/// Resolve `cands` (sorted by key, as `collect_candidates` returns
/// them) into vertices.
pub(crate) fn resolve(
    cands: &[CandidateVertex],
    ctx: &ResolutionContext<'_>,
    options: ResolutionOptions,
) -> Result<Resolution, ResolutionDecline> {
    let mut res = Resolution {
        group_of: vec![usize::MAX; cands.len()],
        ..Resolution::default()
    };
    for (index, comp) in components(cands).into_iter().enumerate() {
        if comp.len() > 1 {
            res.components += 1;
        }
        let first_group = res.groups.len();
        let starts = (
            first_group,
            res.separations.len(),
            res.order_conflicts.len(),
        );
        for &c in &comp {
            let cand = &cands[c];
            let mut joined = false;
            let mut capped: Option<(usize, f64)> = None;
            // The groups by their anchors' distance, nearest first (ties
            // in group order): a candidate overlapping two vertices
            // joins the one it lies at, not the one minted first (a
            // record end on a hit, 1.5e-6 below an operand vertex its
            // wider ball also reaches, joined the vertex, PK-1165).
            let mut order: Vec<usize> = (first_group..res.groups.len()).collect();
            order.sort_by(|&x, &y| {
                let d = |g: usize| {
                    cands[res.groups[g].anchor]
                        .position
                        .distance_to(&cand.position)
                };
                d(x).total_cmp(&d(y)).then(x.cmp(&y))
            });
            for g in order {
                let group = &res.groups[g];
                let touches = group.members.iter().any(|&m| linked(&cands[m], cand));
                if !touches {
                    continue;
                }
                let clash = group
                    .members
                    .iter()
                    .find_map(|&m| incompatibility(ctx, &cands[m], cand).map(|why| (m, why)));
                if let Some((m, why)) = clash {
                    res.separations.push((m, c, why));
                    continue;
                }
                let component_groups = &res.groups[first_group..];
                if let Some((w, record)) = super::record_order::reversal(
                    cands,
                    ctx.records,
                    component_groups,
                    Some(g - first_group),
                    c,
                ) {
                    res.separations
                        .push((w, c, Incompatibility::OutOfRecordOrder { record }));
                    continue;
                }
                let anchor = &cands[group.anchor];
                let needed = group
                    .tolerance
                    .max(anchor.position.distance_to(&cand.position) + cand.radius);
                // Growth the crossing angles explain is allowed past the
                // cap, and what a member already carries is no growth;
                // the cap bounds what nothing explains.
                if needed > options.allowed(cands, group.anchor, &group.members, c) {
                    capped.get_or_insert((g, needed));
                    continue;
                }
                let group = &mut res.groups[g];
                group.members.push(c);
                group.tolerance = needed;
                res.group_of[c] = g;
                joined = true;
                break;
            }
            if joined {
                continue;
            }
            if let Some((group, needed)) = capped {
                return Err(ResolutionDecline::ToleranceGrowthExceeded {
                    group,
                    candidate: c,
                    needed,
                    cap: options.growth_cap,
                });
            }
            if let Some((w, record)) = super::record_order::reversal(
                cands,
                ctx.records,
                &res.groups[first_group..],
                None,
                c,
            ) {
                res.order_conflicts.push((res.group_of[w], c, record));
            }
            res.group_of[c] = res.groups.len();
            res.groups.push(VertexGroup {
                anchor: c,
                members: vec![c],
                tolerance: cand.radius,
            });
        }
        super::partition::settle(cands, ctx, options, (index, &comp), starts, &mut res)?;
    }
    Ok(res)
}
