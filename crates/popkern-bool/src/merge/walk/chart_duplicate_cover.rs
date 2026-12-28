//! I5 — duplicate-cover dedup (split from `chart_subdivision` per
//! the file-size rule).

use super::chart_subdivision::{FaceChartSubdivision, FilteredRecord};
use crate::merge::graph::IntersectionGraph;

/// I5 — duplicate-cover dedup: coplanar overlap records trace
/// chart segments that COINCIDE with boundary edges (or with each
/// other). The duplicate cover bounds no region and unbalances
/// every junction it touches (measured on the flush-gusset weld:
/// ±1 in/out at each overlap endpoint, whole faces falling back).
/// Boundary edges outrank records; between records, the lower
/// index wins. Comparison is geometric (endpoint + midpoint UVs,
/// either direction) so it is authoring-order independent.
pub(super) fn dedup_duplicate_covers(
    graph: &IntersectionGraph,
    sub: &mut FaceChartSubdivision,
    overlap_pairs: &[crate::merge::graph::FacePair],
    tolerance: &popkern_core::tolerance::Tolerance,
) {
    let hes: Vec<usize> = sub.embeddings.keys().copied().collect();
    let mut scale = 0.0_f64;
    for emb in sub.embeddings.values() {
        let (s, e) = (emb.uv[0], emb.uv[emb.uv.len() - 1]);
        scale = scale.max((s.0 - e.0).abs() + (s.1 - e.1).abs());
    }
    // Tuned at the 1e-6 resolution (fixed-resolution S2): unscaled, at
    // 1e-8 it read a step 1.5 tolerances high as the curve below it and
    // dropped the step's edges (a non-manifold union, FD3 S3).
    let tol = 1e-7 * popkern_core::tuned_scale() * (1.0 + scale);
    // On a u-periodic chart, runs are not yet anchored to one branch
    // here: a closed rim and the record tracing it can sit a whole
    // period apart in u, so u compares modulo the period (measured,
    // PK-925: a cone's base rim on a coaxial cylinder wall and the
    // record along it were never deduplicated, the face fell back to
    // the 3D-Newell walk and served the rim as its own face).
    let u_period = sub.u_period;
    let near = |a: (f64, f64), b: (f64, f64)| -> bool {
        let du = a.0 - b.0;
        let du = match u_period {
            Some(p) if p > 0.0 => du - p * (du / p).round(),
            _ => du,
        };
        du.abs() < tol && (a.1 - b.1).abs() < tol
    };
    let seg = |h: usize| -> ((f64, f64), (f64, f64), (f64, f64)) {
        let uv = &sub.embeddings[&h].uv;
        (uv[0], uv[uv.len() / 2], uv[uv.len() - 1])
    };
    // The middle SAMPLE is a parameter statement: a record clipped
    // from a closed circle samples its span non-uniformly, and its
    // middle sample sat 5e-3 along the boundary edge it traces from
    // the edge's own (measured, PK-942: a torus halved on its equator
    // under rotation_z(0.75) kept all eight record duplicates and every
    // face fell back to the 3D-Newell walk). Either middle lying on the
    // other's polyline is the same statement made geometrically.
    let on_polyline = |p: (f64, f64), h: usize| -> bool {
        sub.embeddings[&h].uv.windows(2).any(|w| {
            let (a, b) = (w[0], w[1]);
            let pu = match u_period {
                Some(per) if per > 0.0 => p.0 - per * ((p.0 - a.0) / per).round(),
                _ => p.0,
            };
            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
            let l2 = (dx * dx + dy * dy).max(1e-300);
            let t = (((pu - a.0) * dx + (p.1 - a.1) * dy) / l2).clamp(0.0, 1.0);
            (pu - a.0 - dx * t).powi(2) + (p.1 - a.1 - dy * t).powi(2) < tol * tol
        })
    };
    let is_record = |h: usize| -> bool {
        matches!(
            graph.half_edges[h].source,
            crate::merge::graph::EdgeSource::Shared { .. }
        )
    };
    // An end at a pole node: its u is the chart's convention there, not
    // a place (a seam stub and a record leaving a ball's pole along it
    // read u 1.5e-5 and 7e-10 there, PK-1187), so two runs leaving
    // the same pole node start at the same point.
    let ends = |h: usize| {
        let he = &graph.half_edges[h];
        (he.origin, graph.half_edges[he.twin].origin)
    };
    let at_singular = |p: (f64, f64), q: (f64, f64), m: usize, n: usize| {
        near(p, q) || (m == n && sub.singular_nodes.contains_key(&m))
    };
    let mut drop: Vec<(usize, usize)> = Vec::new();
    for (i, &a) in hes.iter().enumerate() {
        for &b in hes.iter().skip(i + 1) {
            if graph.half_edges[a].twin == b {
                continue; // twins are the two sides of one edge
            }
            let (sa, ma, ea) = seg(a);
            let (sb, mb, eb) = seg(b);
            let ((na0, na1), (nb0, nb1)) = (ends(a), ends(b));
            let same = at_singular(sa, sb, na0, nb0) && at_singular(ea, eb, na1, nb1);
            let reversed = at_singular(sa, eb, na0, nb1) && at_singular(ea, sb, na1, nb0);
            if !(same || reversed) {
                continue;
            }
            // Chords drawn between other points of one arc pass beside its
            // middle by their sag: the curves themselves decide where the
            // graph holds both (one ring of a wire cut along the joint of
            // two of its pieces, a record from each).
            let one = match apart_in_space(graph, a, b, tolerance) {
                Some(apart) => !apart,
                None => near(ma, mb) || (on_polyline(ma, b) && on_polyline(mb, a)),
            };
            if !one {
                continue;
            }
            match (is_record(a), is_record(b)) {
                (true, false) => drop.push((a, b)),
                (false, true) => drop.push((b, a)),
                (true, true) => drop.push((b, a)),
                (false, false) => {} // two boundary edges: not ours to judge
            }
        }
    }
    for (d, k) in drop {
        if sub.embeddings.remove(&d).is_some() {
            sub.report.filtered.push(FilteredRecord::DuplicateCover {
                dropped: d,
                kept: k,
            });
        }
    }
    // PARTIAL covers: overlap records are windowed at different
    // nodes than the boundary edges they trace (a weld trace can
    // span half of one boundary edge and all of the next), so
    // segment-identity misses them. SCOPE: only records authored
    // by a known coplanar overlap pair — unconditional
    // sample-on-polyline dropping was measured to also remove
    // records that legitimately bound flush regions (two bool
    // fixtures regressed). Within the overlap pair the semantics
    // are exact: the record traces IN the shared plane, so where
    // it lies on this face's boundary the boundary already
    // bounds, and the record covers nothing new.
    let from_overlap_pair = |h: usize| -> bool {
        match &graph.half_edges[h].source {
            crate::merge::graph::EdgeSource::Shared {
                face_a,
                face_b,
                operands,
            } => {
                let face = |operand, face| crate::merge::graph::FaceRef { operand, face };
                let pair = (face(operands[0], *face_a), face(operands[1], *face_b));
                overlap_pairs.contains(&pair)
            }
            _ => false,
        }
    };
    let boundary_polys: Vec<Vec<(f64, f64)>> = sub
        .embeddings
        .iter()
        .filter(|(h, _)| !is_record(**h))
        .map(|(_, e)| e.uv.clone())
        .collect();
    let on_boundary = |p: (f64, f64)| -> bool {
        for poly in &boundary_polys {
            for w in poly.windows(2) {
                let (a, b) = (w[0], w[1]);
                let (dx, dy) = (b.0 - a.0, b.1 - a.1);
                let l2 = (dx * dx + dy * dy).max(1e-300);
                let t = (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / l2).clamp(0.0, 1.0);
                let d2 = (p.0 - a.0 - dx * t).powi(2) + (p.1 - a.1 - dy * t).powi(2);
                if d2 < tol * tol {
                    return true;
                }
            }
        }
        false
    };
    let overlap_hes: Vec<usize> = sub
        .embeddings
        .keys()
        .copied()
        .filter(|&h| from_overlap_pair(h))
        .collect();
    for h in overlap_hes {
        let covered = sub.embeddings[&h].uv.iter().all(|&p| on_boundary(p));
        if covered && sub.embeddings.remove(&h).is_some() {
            sub.report.filtered.push(FilteredRecord::DuplicateCover {
                dropped: h,
                kept: usize::MAX,
            });
        }
    }
}

/// Whether half-edges `a` and `b` run apart in space: either curve's
/// middle lies farther than the linear reach from the other curve: the
/// measure a chain says a curve runs along an edge by. Read at twice that,
/// a chord 1.6e-8 inside a cap's rim was the rim to the cap and a cut to the
/// ball it came from (corpus CB-V). However close the chart puts them: the
/// chart tolerance scales with the face's parameter span, and on a
/// 116-unit near-tangent cap face it allowed 1.2e-5, taking a 1e-5
/// lens's two sides for one curve. Distance to the curve, not between
/// parameter middles, which sit apart along one curve sampled
/// non-uniformly. `None` where the graph does not hold both curves: the
/// chart's verdict stands.
fn apart_in_space(
    graph: &IntersectionGraph,
    a: usize,
    b: usize,
    tolerance: &popkern_core::tolerance::Tolerance,
) -> Option<bool> {
    use popkern_core::geometry::curve::{CurveEval, closest_point_in_window};
    let curve = |h: usize| {
        let he = &graph.half_edges[h];
        he.curve
            .as_ref()
            .or_else(|| graph.half_edges[he.twin].curve.as_ref())
    };
    let (ca, cb) = (curve(a)?, curve(b)?);
    let off = |from: &popkern_core::geometry::curve::CurveOnEdge,
               to: &popkern_core::geometry::curve::CurveOnEdge| {
        let p = from.geometry.point_at(0.5 * (from.t_start + from.t_end));
        let t = closest_point_in_window(&to.geometry, &p, to.t_start, to.t_end);
        to.geometry.point_at(t).distance_to(&p)
    };
    Some(off(ca, cb).max(off(cb, ca)) > tolerance.linear_reach())
}
