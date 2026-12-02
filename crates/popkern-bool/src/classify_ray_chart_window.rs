//! The classify ray's NURBS chart window: the seam wrap and the knot
//! span the edge band is capped by (split from `classify_ray.rs` under
//! the file-size cap).
//!
//! A NURBS face is queried over a padded window, and a hit deep in the
//! pad is an extended-basis phantom, skipped. A chart closed in a
//! direction whose face spans the whole period (a revolved profile, a
//! closed tube) has no edge at its seam: a hit past one end is the
//! surface beyond the seam, the solver reporting it a period off. Read
//! there it was skipped, the ray's parity read even, and a point inside
//! a revolved NURBS body voted outside (tier scene 15795, RT-N: a torus
//! held in a revolved NURBS body declined `RelationUndecided`).

use popkern_core::geometry::chart::ChartDescriptor;
use popkern_core::geometry::surface::SurfaceGeometry;

/// The periods of `surface`'s chart in the directions the face's
/// window `(u, v)` spans whole; `None` in a direction that is not
/// closed or that the face covers only in part.
pub(super) fn whole_periods(
    surface: &SurfaceGeometry,
    (u, v): ((f64, f64), (f64, f64)),
) -> (Option<f64>, Option<f64>) {
    if !matches!(surface, SurfaceGeometry::Nurbs(_)) {
        return (None, None);
    }
    let (pu, pv) = ChartDescriptor::periods_of(surface);
    let whole = |p: Option<f64>, (lo, hi): (f64, f64)| p.filter(|p| hi - lo >= p * (1.0 - 1.0e-9));
    (whole(pu, u), whole(pv, v))
}

/// `x` brought into `[lo, hi]` by `period` when it lies past either
/// end; unchanged without a period.
pub(super) fn into_window(x: f64, period: Option<f64>, (lo, hi): (f64, f64)) -> f64 {
    match period {
        Some(p) if x < lo => x + p,
        Some(p) if x > hi => x - p,
        _ => x,
    }
}

/// Width of the distinct knot span holding `x` (clamped into the knot
/// range, the last span at the last knot); infinite when degenerate.
pub(super) fn knot_span_width(knots: &[f64], x: f64) -> f64 {
    let mut distinct: Vec<f64> = Vec::new();
    for &k in knots {
        if distinct.last().is_none_or(|&last| k > last + 1e-15) {
            distinct.push(k);
        }
    }
    if distinct.len() < 2 {
        return f64::INFINITY;
    }
    let i = distinct
        .windows(2)
        .position(|w| x < w[1])
        .unwrap_or(distinct.len() - 2);
    distinct[i + 1] - distinct[i]
}

#[cfg(test)]
#[path = "classify_ray_band_tests.rs"]
mod band_tests;
#[cfg(test)]
#[path = "classify_ray_seam_wrap_tests.rs"]
mod tests;
