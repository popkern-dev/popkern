//! One crossing cut by seams is ordered once.
//!
//! Where an intersection curve runs over a seam of a face it lies on it is cut
//! there, and the same faces go on about it: the order round it is the same on
//! both sides. A stub of it, 1.7e-7 long between a touch and a ball's seam, had
//! an order of its own, read where the two surfaces lie 1e-14 apart, and the
//! wall between the bodies got both its sides in one region (corpus SB-V
//! 16901). The longest piece is ordered and the others follow it. At a touch
//! four pieces meet, or a boundary does, and nothing is carried through one.

use std::collections::BTreeMap;

use popkern_core::topology::FaceHandle;

use super::ids::{EdgeId, FinId, VertexId};
use super::model::CellComplex;
use super::radial::station;

/// Points along an edge its length is read at.
const STATIONS: usize = 8;

/// Two pieces of one crossing, and the vertex a seam cut it at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Carry {
    /// The piece already ordered.
    pub from: EdgeId,
    /// The piece that goes on past `at`.
    pub to: EdgeId,
    /// Where they were cut.
    pub at: VertexId,
}

/// The order the crossings' pieces are ordered in: the longest of each on its
/// own (`None`), then the rest from a neighbour.
pub(super) fn sequence(c: &CellComplex) -> Vec<(EdgeId, Option<Carry>)> {
    let mut onward: BTreeMap<usize, Vec<(EdgeId, VertexId)>> = BTreeMap::new();
    for (a, b, at) in cuts(c) {
        onward.entry(a.index()).or_default().push((b, at));
        onward.entry(b.index()).or_default().push((a, at));
    }
    let ids = (0..c.edges.len()).map(EdgeId::from_index);
    let mut longest: Vec<(EdgeId, f64)> = ids
        .map(|e| {
            let cut = onward.contains_key(&e.index());
            (e, if cut { length(c, e) } else { 0.0 })
        })
        .collect();
    longest.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.index().cmp(&b.0.index())));
    let mut done = vec![false; c.edges.len()];
    let mut out = Vec::with_capacity(c.edges.len());
    for (first, _) in longest {
        if std::mem::replace(&mut done[first.index()], true) {
            continue;
        }
        out.push((first, None));
        let mut next = vec![first];
        while let Some(from) = next.pop() {
            for &(to, at) in onward.get(&from.index()).into_iter().flatten() {
                if !std::mem::replace(&mut done[to.index()], true) {
                    out.push((to, Some(Carry { from, to, at })));
                    next.push(to);
                }
            }
        }
    }
    out
}

/// The vertices at which seams, and nothing else, cut a crossing in two.
fn cuts(c: &CellComplex) -> Vec<(EdgeId, EdgeId, VertexId)> {
    let mut about: BTreeMap<usize, (VertexId, Vec<EdgeId>)> = BTreeMap::new();
    for (i, e) in c.edges.iter().enumerate() {
        for v in [e.start, e.end] {
            let here = about.entry(v.index()).or_insert_with(|| (v, Vec::new()));
            here.1.push(EdgeId::from_index(i));
        }
    }
    let cut = |(v, edges): (VertexId, Vec<EdgeId>)| {
        let crosses = |e: &&EdgeId| c.edges[e.index()].radial.len() >= 3;
        let (crossings, rest): (Vec<_>, Vec<_>) = edges.iter().partition(crosses);
        match crossings[..] {
            [a, b] if a != b && rest.iter().all(|&&e| is_seam(c, e)) => Some((*a, *b, v)),
            _ => None,
        }
    };
    about.into_values().filter_map(cut).collect()
}

/// Whether `edge` parts pieces of one operand face from each other only.
fn is_seam(c: &CellComplex, edge: EdgeId) -> bool {
    match c.edges[edge.index()].radial[..] {
        [a, b] => owner(c, a).is_some_and(|o| owner(c, b) == Some(o)),
        _ => false,
    }
}

/// The operand face `fin`'s is a piece of.
fn owner(c: &CellComplex, fin: FinId) -> Option<(usize, FaceHandle)> {
    let face = c.faces.get(c.fins.get(fin.index())?.face.index())?;
    face.owners.first().map(|o| (o.operand, o.face))
}

fn length(c: &CellComplex, edge: EdgeId) -> f64 {
    let at = |k: usize| station(c, edge, k as f64 / STATIONS as f64).map(|(p, _)| p);
    let points: Vec<_> = (0..=STATIONS).filter_map(at).collect();
    points.windows(2).map(|w| w[0].distance_to(&w[1])).sum()
}

/// The order about `carry.to` as the one about `carry.from`, ordered already,
/// gives it: each fin coming to the cut goes on as the one leaving it on the
/// same operand face. `None` where the faces about the two are not the same,
/// one each way.
pub(super) fn carried(c: &CellComplex, Carry { from, to, at }: Carry) -> Option<Vec<FinId>> {
    let (e, f) = (&c.edges[from.index()], &c.edges[to.index()]);
    if e.radial.len() != f.radial.len() || e.start == e.end || f.start == f.end {
        return None;
    }
    // Whether a fin of `edge` runs away from the cut.
    let leaves = |edge: &super::model::ComplexEdge, fin: FinId| {
        (edge.start == at) == c.fins[fin.index()].forward
    };
    let goes_on = |fin: &FinId| -> Option<FinId> {
        let face = owner(c, *fin)?;
        let same = |g: &&FinId| owner(c, **g) == Some(face) && leaves(f, **g) != leaves(e, *fin);
        let mut found = f.radial.iter().filter(same);
        found.next().copied().filter(|_| found.next().is_none())
    };
    let mut order: Vec<FinId> = e.radial.iter().map(goes_on).collect::<Option<_>>()?;
    let mut each = order.clone();
    each.sort_by_key(|g| g.index());
    each.dedup();
    if each.len() != order.len() {
        return None;
    }
    // Counter-clockwise about each edge's own way.
    if (e.end == at) != (f.start == at) {
        order.reverse();
    }
    Some(order)
}

#[cfg(test)]
#[path = "radial_arms_tests.rs"]
mod tests;
