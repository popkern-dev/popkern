//! A half-edge's run on a chart, sampled from its stored pcurve.

use popkern_core::geometry::curve::{CurveEval, CurveOnEdge};
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};

use popkern_core::geometry::pcurve::Pcurve;

use super::{N_SAMPLES, RunWithRefinedEnds};

/// Sample a pcurve into a run, verified against the half-edge's 3D
/// curve so a stale full-range pcurve on a split half-edge cannot
/// produce a wrong-span embedding. Tries the 3D curve's parameter
/// window directly on the pcurve first (split edges share the parent's
/// parameter space when consistent), then the pcurve's own full range;
/// each candidate must 3D-verify at both ends and the middle. Returns
/// `None` when neither verifies (caller falls through to projection).
pub(super) fn pcurve_run(
    pc: &Pcurve,
    curve: Option<&CurveOnEdge>,
    curve_is_own: bool,
    surface: &SurfaceGeometry,
) -> Option<RunWithRefinedEnds> {
    let verify = |s0: f64, s1: f64| -> bool {
        let Some(c) = curve else {
            // No 3D curve to verify against: accept the pcurve range.
            return true;
        };
        // The stored 3D curve runs in the OWNER's direction; when it
        // was borrowed from the twin the parameter window maps
        // reversed relative to `pc`'s owner. Both orders are checked.
        let (t0, t1) = if curve_is_own {
            (c.t_start, c.t_end)
        } else {
            (c.t_end, c.t_start)
        };
        let p3 = |t: f64| c.geometry.point_at(t);
        // Lengths in space: the absolute 1 and the span floor read the
        // tuned scale (fixed-resolution.md S2).
        let tuned = popkern_core::tuned_scale();
        let span = p3(t0).distance_to(&p3(t1)).max(1e-9 * tuned);
        let tol = 1e-6 * (tuned + span);
        for (fs, ft) in [(0.0, 0.0), (0.5, 0.5), (1.0, 1.0)] {
            let uv = pc.point_at(s0 + (s1 - s0) * fs);
            let on_surface = surface.point_at(uv.x, uv.y);
            let on_curve = p3(t0 + (t1 - t0) * ft);
            if on_surface.distance_to(&on_curve) > tol {
                return false;
            }
        }
        true
    };

    let mut window: Option<(f64, f64)> = None;
    if let Some(c) = curve {
        let (w0, w1) = if curve_is_own {
            (c.t_start, c.t_end)
        } else {
            (c.t_end, c.t_start)
        };
        // A DEGENERATE 3D window (a zero-length pole edge — the
        // chart's collapsed v-border) trivially verifies at a single
        // point and would collapse the run; the pcurve's own full
        // range carries the real border span (measured: a sphere's
        // pole edge pcurve spans the whole u-line while its 3D curve
        // has zero extent).
        let span3 = c
            .geometry
            .point_at(c.t_start)
            .distance_to(&c.geometry.point_at(c.t_end));
        if span3 > 1e-9 && verify(w0, w1) {
            window = Some((w0, w1));
        }
    }
    if window.is_none() && verify(pc.t_start, pc.t_end) {
        window = Some((pc.t_start, pc.t_end));
    }
    let (s0, s1) = window?;
    let ts = super::chart_embedding_unfold::run_parameters(pc, surface, (s0, s1), N_SAMPLES);
    let of = |t: f64| {
        let p = pc.point_at(t);
        (p.x, p.y)
    };
    let mut run: Vec<(f64, f64)> = ts.iter().map(|&t| of(t)).collect();
    // Endpoint-refined direction samples at δ = span/1000, carried
    // BESIDE the run (see `ChartEmbedding::refined_first`).
    let part = |x: f64| of(s0 + (s1 - s0) * x);
    let (d0, d1) = (part(1.0e-3), part(1.0 - 1.0e-3));
    if let [_, second, .., before, _] = ts[..] {
        let stations = ((second - s0) / (s1 - s0), (s1 - before) / (s1 - s0));
        let at = |x: f64, _| Some(part(x));
        super::chart_embedding_ends::follow_bends(&mut run, (d0, d1), stations, &at);
    }
    Some((run, Some(d0), Some(d1)))
}
