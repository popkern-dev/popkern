//! Where a resolved vertex sits: at the member lying on the most of its
//! group's operand edges.
//!
//! A group anchors at the member that started it, the lowest in source
//! order, and the graph puts every node of the vertex there. Every
//! operand edge a member lies on passes through the vertex, so the
//! graph splits it at the anchor, judging on-edge to the snap: an
//! anchor on one edge only can lie past the snap from another the group
//! holds (measured, generated corpus YC-V 963: a hit of a cylinder's
//! edge respelled 2e-6 inside a record that ends on a cone's rim
//! anchored the group holding the rim's own hit on the cylinder and the
//! record's end, both on the cylinder's edge and the rim; the rim stayed
//! unsplit at the vertex, the record ended off its face's boundary and
//! the walk found no loop successor). A member on more of the group's
//! edges is the more constrained point and every edge it lies on meets
//! it within the snap, so it anchors the group instead. An operand
//! vertex keeps its group: its place is the operand's.
//!
//! A group grown past the growth cap (a near-tangent crossing's measured
//! stretch, `crossing_stretch`) holds members far apart along an edge
//! grazing a face, and its edges and records end at their own members:
//! the vertex sits at the member covering every member's ball with the
//! least growth, the most edges deciding a tie. Measured (generated
//! corpus CW-V 8605, QW-V 20394): anchored at an edge-face hit, a record
//! ending 3.9e-4 along the grazing edge from it served an edge whose
//! curve and trims disagreed past the model's imprecision, and a
//! meeting of two records 4.1e-5 from it split the record the hit did
//! not lie on off its curve; the record end and the meeting, whose
//! radii the hit's ball fits inside, need less growth. A group whose
//! members straddle the hit (CT-V 7401: record ends 7e-4 either side
//! of it) keeps it, its centre.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::topology::EdgeHandle;

use super::candidates::{CandidateVertex, Incidence, SourceKind};
use super::resolve::Resolution;

/// How many operand edges a candidate lies on within the edge's own
/// tolerance, at least `reach`, measured at its incidence's edge
/// parameter (an incidence alone may be as wide as the candidate's
/// radius plus the edge's tolerance; an edge whose curve carries a
/// tolerance of its own holds its hit within it: measured at the bare
/// reach, a hit 9.6e-4 off its imported edge's curve counted on no edge
/// and its group moved 5.9e-4 onto a record end).
fn edges_on(
    c: &CandidateVertex,
    operands: super::operands::Operands<'_>,
    (linear, reach): (f64, f64),
) -> usize {
    c.incidence
        .iter()
        .filter(|inc| match **inc {
            Incidence::Edge { operand, edge, t } => {
                operands[operand].edges.get(edge).is_some_and(|e| {
                    let within = super::candidates::own_tolerance(e.tolerance, linear).max(reach);
                    e.curve.as_ref().is_some_and(|cv| {
                        cv.geometry.point_at(t).distance_to(&c.position) <= within
                    })
                })
            }
            _ => false,
        })
        .count()
}

/// Re-anchor each group of `res` at its member lying within the linear
/// reach on strictly the most operand edges (the first such in member
/// order), or, for a group grown past the growth cap, at its member of
/// least growth ([`least_growth`]), unless it holds an operand vertex;
/// the group's tolerance grows to cover every member's ball from the
/// new anchor.
pub(crate) fn anchor_on_most_edges(
    cands: &[CandidateVertex],
    operands: super::operands::Operands<'_>,
    linear: f64,
    res: &mut Resolution,
) {
    let reach = popkern_core::tolerance::Tolerance::default()
        .with_linear(linear)
        .linear_reach();
    for group in &mut res.groups {
        if group.members.len() < 2
            || group
                .members
                .iter()
                .any(|&m| cands[m].source == SourceKind::OperandVertex)
        {
            continue;
        }
        let count = |m: usize| edges_on(&cands[m], operands, (linear, reach));
        let best = if group.tolerance > super::table::GROWTH_CAP_FACTOR * linear {
            let all: Vec<usize> = std::iter::once(group.anchor)
                .chain(group.members.iter().copied())
                .collect();
            least_growth(cands, &all, 1e-3 * reach, count)
        } else {
            let mut best = group.anchor;
            for &m in &group.members {
                if count(m) > count(best) {
                    best = m;
                }
            }
            best
        };
        if best == group.anchor {
            continue;
        }
        group.anchor = best;
        group.members.retain(|&m| m != best);
        group.members.insert(0, best);
        let at = cands[best].position;
        group.tolerance = group
            .members
            .iter()
            .map(|&m| at.distance_to(&cands[m].position) + cands[m].radius)
            .fold(group.tolerance, f64::max);
    }
}

/// The member of `members` (the anchor first) whose ball, grown to
/// cover every member's (distance plus radius), is smallest: growths
/// within `tie` of each other are one, decided by `count` (more wins),
/// then by member order.
pub(crate) fn least_growth(
    cands: &[CandidateVertex],
    members: &[usize],
    tie: f64,
    count: impl Fn(usize) -> usize,
) -> usize {
    let growth = |a: usize| {
        members
            .iter()
            .map(|&m| cands[a].position.distance_to(&cands[m].position) + cands[m].radius)
            .fold(0.0_f64, f64::max)
    };
    let Some(&first) = members.first() else {
        return 0;
    };
    let mut best = first;
    for &m in &members[1..] {
        let (gm, gb) = (growth(m), growth(best));
        if gm < gb - tie || (gm <= gb + tie && count(m) > count(best)) {
            best = m;
        }
    }
    best
}

/// Each edge-face hit's operand edges with its group's anchor and its
/// own place (`VertexTable::hit_edge_paves`), one per group and edge.
pub(crate) fn hit_edge_paves(
    cands: &[CandidateVertex],
    res: &Resolution,
) -> Vec<(usize, EdgeHandle, Point3, Point3)> {
    let mut seen = std::collections::BTreeSet::new();
    let mut out = Vec::new();
    for (i, c) in cands.iter().enumerate() {
        if c.source != SourceKind::EdgeFaceHit {
            continue;
        }
        let group = res.group_of[i];
        let anchor = cands[res.groups[group].anchor].position;
        // The hit's own edge, its first incidence.
        if let Some(&Incidence::Edge { operand, edge, .. }) = c.incidence.first()
            && seen.insert((group, operand, edge))
        {
            out.push((operand, edge, anchor, c.position));
        }
    }
    out
}

#[cfg(test)]
#[path = "anchor_tests.rs"]
mod tests;
