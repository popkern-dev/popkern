//! Spur edges: an edge run out and back to a vertex nothing else meets.
//!
//! The walk leaves one where a curve overshoots a corner by less than ten
//! tolerances (PK-293). Each goes by core's `kev`. A longer one is a fault
//! further up and stays in sight.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::serve_region::ServeRegion;

/// Report from a spur-collapse pass.
#[derive(Debug, Clone, Copy, Default)]
pub struct SpurCollapseReport {
    /// Spur edges removed, with their tip vertices.
    pub spurs_removed: usize,
}

/// Remove degenerate spur edges, until none is left.
pub fn collapse_degenerate_spur_edges(
    brep: &mut BRep,
    tolerance: &Tolerance,
) -> SpurCollapseReport {
    collapse_degenerate_spur_edges_in(brep, tolerance, &ServeRegion::Whole)
}

/// [`collapse_degenerate_spur_edges`] on the edges both of whose sides
/// `region` admits (removals create nothing, so the region stays exact).
pub(crate) fn collapse_degenerate_spur_edges_in(
    brep: &mut BRep,
    tolerance: &Tolerance,
    region: &ServeRegion,
) -> SpurCollapseReport {
    let mut report = SpurCollapseReport::default();
    while retire_one_mev_spur(brep, tolerance.linear() * 10.0, region) {
        report.spurs_removed += 1;
    }
    report
}

/// Retire ONE short MEV spur (tip valence 1) via the transactional
/// `kev` operator. Returns whether anything was removed.
fn retire_one_mev_spur(brep: &mut BRep, length_gate: f64, region: &ServeRegion) -> bool {
    // The short edges first (each as its half-edge and twin): the
    // valence census over every half-edge is paid only when one exists
    // (PK-815: every boolean's result).
    let short: Vec<_> = brep
        .edges
        .iter()
        .filter_map(|(eh, d)| {
            let he = brep.half_edges.get(d.half_edge)?;
            let twin_h = he.mate().filter(|&m| m != d.half_edge)?;
            let twin = brep.half_edges.get(twin_h)?;
            let a = brep.vertices.get(he.origin)?.position;
            let b = brep.vertices.get(twin.origin)?.position;
            (a.distance_to(&b) <= length_gate && region.admits_edge(brep, eh))
                .then_some((d.half_edge, twin_h))
        })
        .collect();
    if short.is_empty() {
        return false;
    }
    // Dense on the vertex handles.
    let mut valence: slotmap::SecondaryMap<popkern_core::topology::VertexHandle, usize> =
        slotmap::SecondaryMap::with_capacity(brep.vertices.len());
    for (_, he) in brep.half_edges.iter() {
        if let Some(n) = valence.get_mut(he.origin) {
            *n += 1;
        } else {
            valence.insert(he.origin, 1);
        }
    }
    let origin_valence = |h| {
        brep.half_edges
            .get(h)
            .and_then(|he| valence.get(he.origin).copied())
            .unwrap_or(0)
    };
    // `kev` removes the edge plus the TWIN's origin (the tip); pick
    // whichever half-edge points INTO a valence-1 tip.
    let candidates: Vec<_> = short
        .into_iter()
        .filter_map(|(he, twin)| {
            if origin_valence(twin) == 1 {
                Some(he)
            } else if origin_valence(he) == 1 {
                Some(twin)
            } else {
                None
            }
        })
        .collect();
    for he_into_tip in candidates {
        if brep.half_edges.contains_key(he_into_tip)
            && !tip_at_chart_singularity(brep, he_into_tip)
            && brep.kev(he_into_tip).is_ok()
        {
            return true;
        }
    }
    false
}

/// Whether the tip a spur half-edge points into is a pole of its face's
/// chart (one partial vanishing beside the other: a sphere's pole, a
/// cone's apex). A seam meeting its pole runs out and back with the
/// pole at valence one: that is how a chart pole is held, not walk
/// residue. Retired, a ball's seam stub 1e-5 long, where a rod's rim
/// crossed the seam that far from the pole, took the pole with it, and
/// the face's chart lost the pole the mesher closes it through (the
/// ball meshed as slivers, its volume read 7.13 for 120.22, PK-1176).
fn tip_at_chart_singularity(
    brep: &BRep,
    he_into_tip: popkern_core::topology::HalfEdgeHandle,
) -> bool {
    let Some(he) = brep.half_edges.get(he_into_tip) else {
        return false;
    };
    let Some(tip) = he
        .mate()
        .and_then(|t| brep.half_edges.get(t))
        .and_then(|t| brep.vertices.get(t.origin))
        .map(|v| v.position)
    else {
        return false;
    };
    let Some(surface) = brep
        .loops
        .get(he.loop_)
        .and_then(|l| brep.faces.get(l.face))
        .and_then(|f| f.surface.as_ref())
    else {
        return false;
    };
    // Asked of the chart service in space: the tip within the linear
    // tolerance of a singular row's point (it compared the partials at
    // 1e-6).
    let descriptor = popkern_core::geometry::chart::ChartDescriptor::of(
        &surface.geometry,
        &Tolerance::default(),
    );
    popkern_core::geometry::chart::ops::singular_point_near(
        &descriptor,
        &tip,
        Tolerance::default().linear(),
    )
    .is_some()
}

#[cfg(test)]
#[path = "spur_edge_tests.rs"]
mod tests;
