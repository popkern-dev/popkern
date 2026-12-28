use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;

/// Extract a WRAPPED window `[t_enter, t_exit]` (with `t_exit`
/// beyond the curve's range end) from a CLOSED curve: the kept span
/// runs through the parameter seam. A closed curve's anchor is
/// arbitrary — extract `[t_enter, t_max]` and `[t_min, t_exit −
/// period]` and re-anchor the second piece after the first (C0
/// splice; the pieces meet AT the seam point). Wrapping is an
/// explicit caller decision; the plain extraction below clamps.
pub(crate) fn clip_curve_wrapped(
    curve: &NurbsCurve,
    t_enter: f64,
    t_exit: f64,
) -> Option<NurbsCurve> {
    let (t_min, t_max) = curve.parameter_range();
    if t_exit <= t_max + 1e-12 {
        return clip_curve_to_crossings(curve, t_enter, t_exit);
    }
    if t_enter >= t_max - 1e-12 {
        return clip_curve_to_crossings(curve, t_min, t_exit - (t_max - t_min));
    }
    let period = t_max - t_min;
    let t_wrap = t_exit - period;
    if t_wrap <= t_min + 1e-12 {
        return clip_curve_to_crossings(curve, t_enter, t_max);
    }
    // A periodic-form ring's end control points are its ends once clamped.
    let curve = &curve.clamped().ok()?;
    let head = clip_curve_to_crossings(curve, t_enter, t_max)?;
    let mut tail = clip_curve_to_crossings(curve, t_min, t_wrap)?;
    // Re-anchor the tail by the curve's CLOSURE OFFSET: zero (to
    // round-off) on a closed 3D curve, one whole chart period on a
    // periodic pcurve, whose start sits a period below its end. The
    // splice once accepted that jump, folding every seam-crossing pcurve
    // back across the chart (a cap circle's cylinder pcurve ran 2π → 1.03
    // the wrong way).
    // A closed curve's round-off closure gap is NOT a period: only a
    // closure comparable to the curve's own extent re-anchors
    // (relative, so millimetre parts stored in metres behave alike).
    let closure = {
        use popkern_core::geometry::curve::CurveEval as _;
        curve.point_at(t_max) - curve.point_at(t_min)
    };
    let extent = control_extent(curve);
    if closure.length() > 1e-3 * extent {
        for p in &mut tail.control_points {
            *p = *p + closure;
        }
        return head.concatenate_clamped(&tail, 1e-9 * extent).ok();
    }
    head.concatenate_clamped(&tail, closure.length() + 1e-6)
        .ok()
}

/// Bounding-box diagonal of a curve's control net.
fn control_extent(curve: &NurbsCurve) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &curve.control_points {
        for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[k] = lo[k].min(x);
            hi[k] = hi[k].max(x);
        }
    }
    let d: f64 = (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum();
    if d.is_finite() { d.sqrt() } else { 0.0 }
}

pub(crate) fn clip_curve_to_crossings(
    curve: &NurbsCurve,
    t_enter: f64,
    t_exit: f64,
) -> Option<NurbsCurve> {
    let (t_min, t_max) = curve.parameter_range();
    let t0 = t_enter.max(t_min);
    let t1 = t_exit.min(t_max);
    if t1 - t0 < 1e-15 {
        return None;
    }
    // Only a two-point line clips to its chord: a polyline splits (PK-930).
    if curve.degree == 1 && curve.control_points.len() == 2 {
        let (p0, p1) = (curve.point_at(t0), curve.point_at(t1));
        return Some(NurbsCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![p0, p1],
            weights: vec![1.0, 1.0],
        });
    }
    let eps = (t_max - t_min) * 1e-10;
    let right = if t0 - t_min > eps {
        curve.split_at(t0).ok()?.1
    } else {
        curve.clone()
    };
    let (_, r_max) = right.parameter_range();
    if t1 < r_max - eps {
        right.split_at(t1).ok().map(|(left, _)| left)
    } else {
        Some(right)
    }
}

#[cfg(test)]
#[path = "clip_wrapped_tests.rs"]
mod wrapped_tests;
