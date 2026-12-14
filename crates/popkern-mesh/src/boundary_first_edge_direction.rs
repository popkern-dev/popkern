//! Which way a ring walks an edge: its canonical samples and its pcurve
//! each run some way along the curve, and the walk follows the half-edge.
//! An open edge reads it off its ends; a closed edge has one point for
//! both, so it is read away from the closure.

use popkern_core::geometry::chart::ChartDescriptor;
use popkern_core::geometry::{Point3, PortableMath};

use super::EdgeSamples;

/// Whether a half-edge's pcurve runs ALONG the ring-walk direction —
/// the walk mirrors the pcurve window when it does not. Detected from
/// the pcurve endpoint images against the walk origin, EXCEPT closed
/// edges on APERIODIC charts (closed NURBS walls), which walk IN
/// pcurve direction by construction: the endpoint test is 0-vs-0
/// noise there (both ends image to the same 3D point) and a flip
/// lands the seam junction on the wrong geometric-closure copy,
/// which no ring unwrap repairs (PK-449). Periodic charts keep the
/// endpoint test: their ring-level unwrap absorbs copy jumps, and
/// forcing pcurve direction turned a cap-cut sphere's rim into a
/// phantom full wrap.
pub(in crate::boundary_first) fn pcurve_forward_along_walk(
    pc: &popkern_core::geometry::pcurve::Pcurve,
    surface: &popkern_core::geometry::SurfaceGeometry,
    origin: &Point3,
    closed_edge: bool,
) -> bool {
    use popkern_core::geometry::surface::SurfaceEval as _;
    if closed_edge && ChartDescriptor::evaluation_periods_of(surface) == (None, None) {
        return true;
    }
    let p_start = pc.point_at(pc.t_start);
    let p_end = pc.point_at(pc.t_end);
    let s_start = surface.point_at(p_start.x, p_start.y);
    let s_end = surface.point_at(p_end.x, p_end.y);
    s_start.distance_to(origin) <= s_end.distance_to(origin)
}

/// Ring-walk direction decision for one half-edge: returns
/// `(closed_edge, closed_entry_forward, forward)`.
///
/// For a CLOSED edge on an APERIODIC chart the pcurve's authored
/// direction is PHASE-ARBITRARY (a boolean record's fitted pcurve
/// runs whichever way the march seeded), and a seam-crossing edge has
/// its two pcurve ends on the two closure branches: entering on the
/// wrong one span-jumps the ring across the whole chart, the jump
/// segment is uncovered, and encroachment splits churn without
/// converging (PK-454: 1100 open mesh edges on an OCC-valid body).
/// A pcurve closed in the chart has both ends on one branch, and its
/// authored direction stands: the end nearer the last exit was decided by
/// the ends' rounding, and a ball's union walked the closed edge at a
/// touch backwards, its face on both sides of it (generated corpus RB-V
/// 18311, PK-1400).
/// The ENTRY end is the one branch-continuous with the previous ring
/// exit uv; the sample-walk direction is then DERIVED — never probed
/// at the closure point, where every distance is knife-edge — from
/// the pcurve-vs-curve alignment measured at 25% along:
/// `forward = entry == along`. Open edges keep the origin-distance
/// test; closed edges on periodic charts keep the early-image test
/// (their ring-level unwrap absorbs closure-copy jumps — PK-449).
pub(in crate::boundary_first) fn ring_walk_direction(
    pc: &popkern_core::geometry::pcurve::Pcurve,
    surface: &popkern_core::geometry::SurfaceGeometry,
    samples: &EdgeSamples,
    uv_last: Option<(f64, f64)>,
    origin: &Point3,
) -> Option<(bool, Option<bool>, bool)> {
    use popkern_core::geometry::surface::SurfaceEval as _;
    let closed_edge = samples
        .points
        .first()
        .zip(samples.points.last())
        .map(|(a, b)| a.distance_to(b) < 1e-9)
        .unwrap_or(false);
    let aperiodic = ChartDescriptor::evaluation_periods_of(surface) == (None, None);
    // `uv_last` is the previous ring exit ONLY on mixed loops (the
    // caller passes None for all-closed loops, whose pcurve family is
    // authored consistently and keeps the historical rules).
    let closed_entry_forward = if closed_edge && aperiodic {
        let (pt0, pt1) = pc.parameter_range();
        let (a, b) = (pc.point_at(pt0), pc.point_at(pt1));
        // Both ends on one branch: neither is the entry, and the fin's
        // pcurve runs its way.
        let across = (1..8)
            .map(|k| pc.point_at(pt0 + (pt1 - pt0) * f64::from(k) / 8.0))
            .map(|q| (q.x - a.x).phypot(q.y - a.y))
            .fold(0.0, f64::max);
        let two_branches = (b.x - a.x).phypot(b.y - a.y) > 0.25 * across;
        uv_last.filter(|_| two_branches).map(|(lu, lv)| {
            let da = (a.x - lu).powi(2) + (a.y - lv).powi(2);
            let db = (b.x - lu).powi(2) + (b.y - lv).powi(2);
            da <= db
        })
    } else {
        None
    };
    let along = (closed_edge && samples.points.len() >= 4)
        .then(|| closed_pcurve_along_curve(pc, surface, samples))
        .flatten();
    let forward = if let (Some(entry_forward), Some(along)) = (closed_entry_forward, along) {
        entry_forward == along
    } else if closed_edge && samples.points.len() >= 3 {
        along.unwrap_or_else(|| {
            // Three samples run out and back on one chord.
            let (pt0, pt1) = pc.parameter_range();
            let early_uv = pc.point_at(pt0 + (pt1 - pt0) * 0.05);
            let early = surface.point_at(early_uv.x, early_uv.y);
            early.distance_to(&samples.points[1])
                <= early.distance_to(&samples.points[samples.points.len() - 2])
        })
    } else {
        samples.points.first()?.distance_to(origin) <= samples.points.last()?.distance_to(origin)
    };
    Some((closed_edge, closed_entry_forward, forward))
}

/// Whether a CLOSED edge's pcurve runs in its canonical samples' curve
/// order: its images a third and two thirds of the way along, located by
/// arc length from the closure on the samples' polyline, come in that
/// order. Both ends image to the closure point, so a station beside it is
/// knife-edge (a grind's cut round a coil wall, PK-892); and samples are
/// adaptive, so a sample's index says nothing of how far round it lies (a
/// ball's small loop of seven samples, most of them in its first half,
/// was walked backwards on the measuring mesh alone, and its disc read as
/// the rest of the ball: V(A−B) 6.62 for 4.02, PK-1400). `None` where the
/// two feet coincide.
fn closed_pcurve_along_curve(
    pc: &popkern_core::geometry::pcurve::Pcurve,
    surface: &popkern_core::geometry::SurfaceGeometry,
    samples: &EdgeSamples,
) -> Option<bool> {
    use popkern_core::geometry::surface::SurfaceEval as _;
    let (pt0, pt1) = pc.parameter_range();
    let foot = |share: f64| {
        let uv = pc.point_at(pt0 + (pt1 - pt0) * share);
        let q = surface.point_at(uv.x, uv.y);
        let (mut run, mut best) = (0.0, (f64::INFINITY, 0.0));
        for w in samples.points.windows(2) {
            let (chord, length) = (w[1] - w[0], w[0].distance_to(&w[1]));
            let t = (q - w[0]).dot(&chord) / (length * length).max(f64::MIN_POSITIVE);
            let t = t.clamp(0.0, 1.0);
            let gap = q.distance_to(&(w[0] + chord * t));
            if gap < best.0 {
                best = (gap, run + t * length);
            }
            run += length;
        }
        best.1
    };
    let (third, two_thirds) = (foot(1.0 / 3.0), foot(2.0 / 3.0));
    (third != two_thirds).then_some(third < two_thirds)
}

#[cfg(test)]
#[path = "boundary_first_edge_direction_tests.rs"]
mod tests;
