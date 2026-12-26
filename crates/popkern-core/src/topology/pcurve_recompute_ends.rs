//! An edge end on the seam of its face's chart, seated on the copy its edge
//! leaves into (split out of `pcurve_recompute.rs` for the 500-line ratchet).

use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// The chart's evaluation periods, with `ends` (`[u_s, v_s, u_e, v_e]`,
/// the fin's origin and destination projections) seated on the copy of
/// the seam its edge leaves into or arrives from. A clamped NURBS chart
/// closed by its geometry (a revolved profile's angle) has no evaluation
/// period, so an end on its seam kept whichever copy its projection
/// returned: an imported seam-side half circle starting on v = 2π read
/// v = 0 there, its walk ran on near 2π, and the interpolant across the
/// jump overshot past the domain, 10–25 off its edge (io1-tc-214). On
/// such an axis an end at the domain's edge takes the copy nearest the
/// curve's projection a thousandth of the way in; an axis whose
/// evaluation wraps is left to the chain.
pub(super) fn seat_seam_ends(
    surface: &SurfaceGeometry,
    curve: &crate::geometry::curve::CurveOnEdge,
    (t_lo, t_hi): (f64, f64),
    mut ends: [f64; 4],
) -> ([f64; 4], (Option<f64>, Option<f64>)) {
    use crate::geometry::chart::ChartDescriptor;
    use crate::geometry::curve::CurveEval;
    let evaluation = ChartDescriptor::evaluation_periods_of(surface);
    let geometric = ChartDescriptor::periods_of(surface);
    let ((u0, u1), (v0, v1)) = surface.parameter_range();
    let axes = [
        (evaluation.0, geometric.0, u0, u1),
        (evaluation.1, geometric.1, v0, v1),
    ];
    for (axis, &(own, period, lo, hi)) in axes.iter().enumerate() {
        let Some(p) = period.filter(|p| own.is_none() && p.is_finite() && *p > 0.0) else {
            continue;
        };
        if !(lo.is_finite() && hi.is_finite()) || (hi - lo - p).abs() > 1e-9 * p {
            continue;
        }
        let seam = 1e-9 * p;
        for (end, fraction) in [(axis, 1e-3), (2 + axis, 1.0 - 1e-3)] {
            let value = ends[end];
            if (value - lo).abs() > seam && (value - hi).abs() > seam {
                continue;
            }
            let inside = curve.geometry.point_at(t_lo + (t_hi - t_lo) * fraction);
            if let Some(uv) = crate::geometry::uv_projection::project_point_to_uv(surface, &inside)
            {
                let toward = if axis == 0 { uv.0 } else { uv.1 };
                ends[end] = if (toward - lo).abs() <= (toward - hi).abs() {
                    lo
                } else {
                    hi
                };
            }
        }
    }
    (ends, evaluation)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
    use crate::geometry::{NurbsCurve, Point3, Vec3};

    /// A clamped cylinder about x, its angle in v with no evaluation
    /// period, and the iso circle at the middle of its length.
    fn clamped_cylinder() -> (SurfaceGeometry, CurveOnEdge, (f64, f64)) {
        let profile = NurbsCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::new(0.0, 31.0, 0.0), Point3::new(42.0, 31.0, 0.0)],
            weights: vec![1.0, 1.0],
        };
        let nurbs = crate::geometry::revolution::revolution_surface(
            &profile,
            &Point3::new(0.0, 0.0, 0.0),
            &Vec3::new(1.0, 0.0, 0.0),
            std::f64::consts::TAU,
        )
        .unwrap_or_else(|e| panic!("revolution: {e}"));
        let surface = SurfaceGeometry::Nurbs(nurbs.clone());
        let (_, (v0, v1)) = surface.parameter_range();
        let curve = CurveOnEdge {
            geometry: CurveGeometry::Nurbs(nurbs.iso_curve_at_u(0.5)),
            t_start: v0,
            t_end: v1,
        };
        (surface, curve, (v0, v1))
    }

    #[test]
    fn a_seam_end_takes_the_copy_its_edge_leaves_into() {
        let (surface, curve, (v0, v1)) = clamped_cylinder();
        let mid = 0.5 * (v0 + v1);
        // An edge leaving the seam into the top half, its origin projected
        // to the bottom copy (io1-tc-214), is seated on the top copy; its
        // destination inside the chart is left alone.
        let (ends, _) = seat_seam_ends(&surface, &curve, (v1, mid), [0.5, v0, 0.5, mid]);
        assert_eq!(ends, [0.5, v1, 0.5, mid]);
        // The mirror: leaving into the bottom half from the top copy.
        let (ends, _) = seat_seam_ends(&surface, &curve, (v0, mid), [0.5, v1, 0.5, mid]);
        assert_eq!(ends, [0.5, v0, 0.5, mid]);
        // An edge arriving at the seam from the top half ends on the top copy.
        let (ends, _) = seat_seam_ends(&surface, &curve, (mid, v1), [0.5, mid, 0.5, v0]);
        assert_eq!(ends, [0.5, mid, 0.5, v1]);
    }
}
