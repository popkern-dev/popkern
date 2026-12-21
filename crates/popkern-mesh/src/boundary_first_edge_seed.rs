//! Knot-seeded initial fractions with alias-proof coarsening for
//! canonical edge sampling (PK-494) — split from
//! `boundary_first_edge_samples.rs` under the 500-line budget. The
//! measured rationale lives on the code below, verbatim from the
//! parent.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::tolerance::Tolerance;

/// Turn measure across ordered interval samples `(fractions, points)`
/// (first and last are the interval ends), in radians.
pub(super) type TurnOver<'a> = dyn Fn(&[f64], &[Point3]) -> f64 + 'a;

/// Seed `fractions` at every distinct interior knot (budgeted), then
/// coarsen alias-proof: merge seeded intervals back while every
/// DISCARDED seed point stays within `chord_height` of the merged
/// chord and (with an angular bound `(max, turn_over)`) the turn
/// measured over the merged interval's seeds stays within `max`.
/// `turn_over(fractions, points)` measures the turn across its
/// ordered samples (first and last are the interval ends).
pub(super) fn knot_seed_and_coarsen(
    geometry: &CurveGeometry,
    t_start: f64,
    t_end: f64,
    chord_height: f64,
    max_turn: Option<(f64, &TurnOver<'_>)>,
    at: &dyn Fn(f64) -> Point3,
    fractions: &mut Vec<f64>,
) {
    // KNOT-SEEDED initial fractions (PK-494): starting from the
    // bare endpoints, the breadth-first sagitta refinement can
    // ALIAS on periodic curves — an interval spanning a whole
    // number of coil turns has its parametric midpoint back in
    // phase with the chord, the deviation test reads ~0, and the
    // interval never splits (measured on a 41-turn crease edge:
    // one surviving segment spanned exactly 20.0 turns — 322
    // metric units of a 776-long chart — and its diametral
    // protecting disk evacuated the ENTIRE interior lattice of
    // the root-band face). Seeding a fraction at every distinct
    // interior knot bounds every initial interval by one knot
    // span (a quarter turn on the canonical helix), where the
    // sagitta test cannot alias. Non-NURBS curves keep the bare
    // endpoints (their sagitta is unimodal per interval).
    if let CurveGeometry::Nurbs(nc) = geometry {
        let (t0, t1) = (t_start, t_end);
        let span = (t1 - t0).abs().max(1e-300);
        let mut seeds: Vec<f64> = nc
            .knots
            .iter()
            .map(|&k| (k - t0) / (t1 - t0))
            .filter(|&f| f > 1e-9 && f < 1.0 - 1e-9)
            .collect();
        seeds.dedup_by(|a, b| (*a - *b).abs() * span < 1e-12 * span.max(1.0));
        // A seed within a quarter of its own knot span of an edge end
        // stays out (PK-690): an edge trimmed just past a knot (the
        // screw thread ends 1.2e-5 of a 1/13 span past one) kept a
        // sample 1% of the local spacing from its vertex, and the
        // needle triangle on that pair folded 82° off the surface.
        // Dropping it leaves the end interval under 1.25 spans, still
        // short enough that the sagitta test cannot alias.
        seeds.retain(|&f| {
            let k = t0 + f * (t1 - t0);
            let span = knot_span_at(&nc.knots, k);
            (k - t0).abs() >= 0.25 * span && (t1 - k).abs() >= 0.25 * span
        });
        // Respect the sample budget: subsample evenly if a very
        // fine knot vector alone would exceed it.
        let budget = 4096usize;
        if seeds.len() > budget {
            let step = seeds.len() as f64 / budget as f64;
            seeds = (0..budget)
                .map(|i| seeds[(i as f64 * step) as usize])
                .collect();
        }
        fractions.extend(seeds);
        fractions.sort_by(f64::total_cmp);
        fractions.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        // Alias-proof coarsening: merge seeded intervals back
        // while every DISCARDED seed point stays within the chord
        // tolerance of the merged chord. Judged on the real seed
        // points — not a parametric midpoint — so a merged
        // interval can never hide interior excursions the way an
        // in-phase midpoint does, and a loose tolerance coarsens
        // back to the historical minimal sample sets (the
        // 2-triangle loose-sphere floor).
        if fractions.len() > 2 {
            let pts: Vec<Point3> = fractions.iter().map(|&f| at(f)).collect();
            let dev = |a: usize, b: usize, k: usize| -> f64 {
                let (pa, pb, pk) = (pts[a], pts[b], pts[k]);
                let (dx, dy, dz) = (pb.x - pa.x, pb.y - pa.y, pb.z - pa.z);
                let l2 = dx * dx + dy * dy + dz * dz;
                if l2 < 1e-300 {
                    return pk.distance_to(&pa);
                }
                let t = (((pk.x - pa.x) * dx + (pk.y - pa.y) * dy + (pk.z - pa.z) * dz) / l2)
                    .clamp(0.0, 1.0);
                let q = Point3::new(pa.x + dx * t, pa.y + dy * t, pa.z + dz * t);
                pk.distance_to(&q)
            };
            let mut kept: Vec<usize> = vec![0];
            let mut s_idx = 0usize;
            let mut j = 1usize;
            while j < fractions.len() {
                let mut end = j;
                while end + 1 < fractions.len() {
                    let candidate = end + 1;
                    let ok = (s_idx + 1..candidate)
                        .all(|k| dev(s_idx, candidate, k) <= chord_height)
                        && max_turn.is_none_or(|(m, turn_over)| {
                            turn_over(&fractions[s_idx..=candidate], &pts[s_idx..=candidate]) <= m
                        });
                    if ok {
                        end = candidate;
                    } else {
                        break;
                    }
                }
                kept.push(end);
                s_idx = end;
                j = end + 1;
            }
            *fractions = kept.iter().map(|&i| fractions[i]).collect();
        }
    }
}

/// Length of the shorter nonzero knot span touching knot value `k`.
/// The knot vector is non-decreasing: the neighbours are found by
/// binary search (a scan per seed was quadratic, and a thousandfold
/// scene's 90 000-knot record spent 80% of its replay here, 1061).
fn knot_span_at(knots: &[f64], k: f64) -> f64 {
    let lo = knots.partition_point(|&x| x < k - 1e-12);
    let hi = knots.partition_point(|&x| x <= k + 1e-12);
    let below = lo.checked_sub(1).map_or(f64::NEG_INFINITY, |i| knots[i]);
    let above = knots.get(hi).copied().unwrap_or(f64::INFINITY);
    (k - below).min(above - k)
}

/// Seed a CLOSED edge (a full circle bounding a face on its own) with
/// quarter turns. Its coincident ends start as one zero-chord interval
/// that neither refinement test can split when the curve is smaller
/// than the chord height: the midpoint sags by the diameter, which is
/// below the chord height, and the end normals are the same normal.
/// Left at two samples it is no ring at all, and the face it bounds
/// falls off the boundary-first path (measured: clevis21.stp's
/// 4e-5-radius drill-point circles — six cone faces declined and
/// meshed open). Quarter turns are what bisection reaches on any
/// larger closed curve, so those sample identically.
pub(super) fn seed_closed_curve(at: &dyn Fn(f64) -> Point3, fractions: &mut Vec<f64>) {
    if fractions.len() != 2 {
        return;
    }
    let (start, end) = (at(0.0), at(1.0));
    if start.distance_to(&end)
        <= 1.0e-12 * (popkern_core::tuned_scale() + at(0.5).distance_to(&start))
    {
        *fractions = vec![0.0, 0.25, 0.5, 0.75, 1.0];
    }
}

/// Give each edge of a two-edge loop a middle sample where neither has
/// one: two edges between the same vertices, each within the chord height
/// of its chord, sample to one segment run out and back, a ring that
/// bounds nothing. A thin overlap's lens, 7.2e-3 long and 1.6e-5 wide,
/// declined on every rung (generated corpus YR-V 4621, PK-1400). The
/// other faces on the edges read the same samples.
pub(super) fn seed_two_edge_loops(
    brep: &popkern_core::topology::BRep,
    samples: &mut popkern_math::hash::FastHashMap<
        popkern_core::topology::EdgeHandle,
        super::EdgeSamples,
    >,
) {
    use popkern_core::geometry::curve::CurveEval as _;
    for l in brep.loops.values() {
        let Some(first) = brep.half_edges.get(l.half_edge) else {
            continue;
        };
        let Some(second) = brep.half_edges.get(first.next) else {
            continue;
        };
        if second.next != l.half_edge || first.edge == second.edge {
            continue;
        }
        let bare = |e| {
            samples
                .get(&e)
                .is_some_and(|s: &super::EdgeSamples| s.fractions.len() == 2)
        };
        if !(bare(first.edge) && bare(second.edge)) {
            continue;
        }
        for edge in [first.edge, second.edge] {
            let Some(c) = brep.edges.get(edge).and_then(|e| e.curve.as_ref()) else {
                continue;
            };
            if let Some(s) = samples.get_mut(&edge) {
                s.fractions.insert(1, 0.5);
                s.points
                    .insert(1, c.geometry.point_at(0.5 * (c.t_start + c.t_end)));
            }
        }
    }
}

/// How far a curve-end sample may sit from its vertex and still be that
/// vertex: the larger effective tolerance of the edge's two vertices
/// (recorded where imported curve ends sit off them, PK-639), floored
/// at 1e-6.
pub(super) fn vertex_snap_gate(
    brep: &popkern_core::topology::BRep,
    half_edge: popkern_core::topology::HalfEdgeHandle,
) -> f64 {
    let ends = || {
        let he = brep.half_edges.get(half_edge)?;
        Some((
            he.origin,
            he.mate().and_then(|m| brep.half_edges.get(m))?.origin,
        ))
    };
    ends()
        .map_or(Tolerance::default().linear(), |(a, b)| {
            brep.vertex_tolerance(a).max(brep.vertex_tolerance(b))
        })
        .max(1.0e-6 * popkern_core::tuned_scale())
}

#[cfg(test)]
mod tests {
    use super::knot_span_at;

    /// The binary search reads the same neighbours as a scan of every
    /// knot, at interior knots, repeated knots and the clamped ends.
    #[test]
    fn knot_span_matches_a_scan_of_every_knot() {
        let knots = [0.0, 0.0, 0.0, 0.1, 0.25, 0.25, 0.5, 0.9, 1.0, 1.0, 1.0];
        let scan = |k: f64| {
            let below = knots
                .iter()
                .copied()
                .filter(|&x| x < k - 1e-12)
                .fold(f64::NEG_INFINITY, f64::max);
            let above = knots
                .iter()
                .copied()
                .filter(|&x| x > k + 1e-12)
                .fold(f64::INFINITY, f64::min);
            (k - below).min(above - k)
        };
        for k in [0.0, 0.05, 0.1, 0.25, 0.3, 0.5, 0.9, 0.95, 1.0] {
            assert_eq!(knot_span_at(&knots, k), scan(k), "at {k}");
        }
    }
}
