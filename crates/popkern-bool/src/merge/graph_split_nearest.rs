//! Nearest parameter on a graph edge's curve window (split from
//! `graph_split.rs` under the file-size ratchet).

use popkern_core::geometry::Point3;

/// Nearest parameter on a curve window to `point`: coarse scan +
/// local ternary refinement. Returns `(t, distance)`. This is the
/// split-parameter workhorse — Newton-based inversion failed
/// outright on mixed-path rational arcs (measured: both hit-splits
/// of a gusset cap arc lost their windows, the stale full window
/// kept re-matching, and the edge was split five ways with
/// duplicate pairs). Its first-minimum single-bracket semantics are
/// LOAD-BEARING for the split-window and curve-adoption sites:
/// delegating to the adaptive multi-sheet inversion cracked a
/// cap-cut sphere's rim windows during PK-449 — multi-sheet
/// robustness lives at the classification site
/// (`point_on_curved_graph_edge`), which is where the density
/// defect was first measured. Only the coarse DENSITY adapts here
/// (PK-451): 32 stays the floor — every window with ≤ 16 NURBS
/// knot spans scans bit-identically to the historical 32-sample
/// body — but a many-turn curve (the 6.5-turn coil seam put 4.9
/// samples per turn at n = 32) gets 2 samples per span so the
/// coarse minimum cannot land on the adjacent turn's basin.
pub(crate) fn nearest_param_on_curve(
    curve: &popkern_core::geometry::CurveOnEdge,
    point: &Point3,
) -> (f64, f64) {
    use popkern_core::geometry::curve::CurveEval;
    let (ta, tb) = (curve.t_start, curve.t_end);
    let n: usize = match &curve.geometry {
        popkern_core::geometry::curve::CurveGeometry::Nurbs(nurbs) => {
            let (lo, hi) = (ta.min(tb), ta.max(tb));
            let mut spans = 0usize;
            let mut last = f64::NEG_INFINITY;
            for &k in &nurbs.knots {
                if k >= lo && k <= hi && k > last {
                    spans += 1;
                    last = k;
                }
            }
            (2 * spans).clamp(32, 4096)
        }
        popkern_core::geometry::curve::CurveGeometry::Line { .. }
        | popkern_core::geometry::curve::CurveGeometry::Circle { .. }
        | popkern_core::geometry::curve::CurveGeometry::Arc { .. }
        | popkern_core::geometry::curve::CurveGeometry::Ellipse { .. }
        | popkern_core::geometry::curve::CurveGeometry::Parabola { .. }
        | popkern_core::geometry::curve::CurveGeometry::Hyperbola { .. } => 32,
    };
    let mut best = (0usize, f64::MAX);
    for i in 0..=n {
        let t = ta + (tb - ta) * i as f64 / n as f64;
        let d = curve.geometry.point_at(t).distance_to(point);
        if d < best.1 {
            best = (i, d);
        }
    }
    // On a closed curve its two ends are one place: the coarse sample
    // there ties at both ends and the first wins, so the bracket beside
    // the other end is refined too (a rim circle's hit 0.05 rad before
    // its closure refined from t = 0 to the vertex, 0.065 off, and the
    // split lost its window; generated corpus YC-X3 982, PK-1309).
    let closed = curve
        .geometry
        .point_at(ta)
        .distance_to(&curve.geometry.point_at(tb))
        <= 1.0e-9;
    let mut brackets = vec![best.0];
    if closed && (best.0 == 0 || best.0 == n) {
        brackets.push(n - best.0);
    }
    let mut out = (ta + (tb - ta) * best.0 as f64 / n as f64, best.1);
    for at in brackets {
        let refined = refine_bracket(curve, point, (ta, tb), (at, n), best.1);
        if refined.1 < out.1 {
            out = refined;
        }
    }
    out
}

/// Ternary refinement of the distance to `point` over the coarse
/// samples either side of sample `at` of `n` over `[ta, tb]`, starting
/// from the coarse distance `coarse`.
fn refine_bracket(
    curve: &popkern_core::geometry::CurveOnEdge,
    point: &Point3,
    (ta, tb): (f64, f64),
    (at, n): (usize, usize),
    coarse: f64,
) -> (f64, f64) {
    use popkern_core::geometry::curve::CurveEval;
    let (mut lo, mut hi) = (
        ta + (tb - ta) * (at.saturating_sub(1)) as f64 / n as f64,
        ta + (tb - ta) * (at + 1).min(n) as f64 / n as f64,
    );
    let mut best_t = ta + (tb - ta) * at as f64 / n as f64;
    let mut best_d = coarse;
    for _ in 0..48 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        let d1 = curve.geometry.point_at(m1).distance_to(point);
        let d2 = curve.geometry.point_at(m2).distance_to(point);
        if d1 < d2 {
            hi = m2;
            if d1 < best_d {
                best_d = d1;
                best_t = m1;
            }
        } else {
            lo = m1;
            if d2 < best_d {
                best_d = d2;
                best_t = m2;
            }
        }
    }
    (best_t, best_d)
}
