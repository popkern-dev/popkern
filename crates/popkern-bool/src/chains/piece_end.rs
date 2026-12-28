//! Moving a piece's end onto its place, in space and in both charts.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use popkern_core::geometry::uv_projection::project_point_to_uv_near;
use popkern_core::tolerance::Tolerance;

use crate::clip_reauthor::reauthor_moved_end;

fn endpoint(piece: &CurveOnSurface, end: bool) -> Point3 {
    let (t0, t1) = piece.curve_3d.parameter_range();
    piece.curve_3d.point_at(if end { t1 } else { t0 })
}

/// Move one endpoint of the piece: the 3D end control point, and each
/// UV chart's end control point re-projected near its current value
/// (clamped NURBS — the endpoint IS a control point).
///
/// A LARGE move (beyond 50× linear) re-authors the whole piece by
/// interpolation through on-curve samples with the corrected end
/// sample instead (as densely as the piece needs, `clip_reauthor`): the bare end-control-point move shifts every
/// point of the final span by the endpoint's delta VECTOR, whose
/// direction rotates off the local tangent along the span — a
/// 6.2e-4 tangential end correction on a 0.44-rad circle arc bent
/// the span 4.0e-5 off both carrier surfaces and the serve failed
/// the curve-surface gate (PK-464). Interpolated samples stay on
/// the fitted curve, so the correction is confined to the last
/// segment, whose ends are both on-surface.
pub(crate) fn set_endpoint_3d_uv(
    piece: &mut CurveOnSurface,
    end: bool,
    r: Point3,
    surf_a: &SurfaceGeometry,
    surf_b: &SurfaceGeometry,
    tolerance: &Tolerance,
) {
    let set_cp = |c: &mut popkern_core::geometry::nurbs_curve::NurbsCurve, p: Point3| {
        if end {
            if let Some(cp) = c.control_points.last_mut() {
                *cp = p;
            }
        } else if let Some(cp) = c.control_points.first_mut() {
            *cp = p;
        }
    };
    // Branch-honest projection: `project_point_to_uv_near` ignores
    // the hint on analytic surfaces and returns the CANONICAL period
    // branch, while the piece's uv pcurve may legitimately live on an
    // unwrapped branch (a seam-split segment of a closed torus lens
    // loop carries v in [2π, 4π] on its second-lap stretch). Pinning
    // a canonical-branch endpoint onto such a curve makes a
    // mixed-branch pcurve whose first segment jumps a whole period —
    // the chart walk's junction direction then points a period away
    // and the wedge matching U-turns the chain, double-claiming the
    // twin sides (measured, PK-484: the rotated torus × torus union's
    // B-flank walked both sides of two lens-chain edges and the
    // assembly stranded 4 record sides). Unwrap each projected
    // coordinate onto the branch of the uv sample it replaces.
    let unwrap_toward = |surf: &SurfaceGeometry, p: (f64, f64), near: (f64, f64)| -> (f64, f64) {
        let (pu, pv) = popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(surf);
        let fold = |x: f64, anchor: f64, period: Option<f64>| match period {
            Some(pp) if pp.is_finite() && pp > 0.0 => x + ((anchor - x) / pp).round() * pp,
            _ => x,
        };
        (fold(p.0, near.0, pu), fold(p.1, near.1, pv))
    };
    let move_d = endpoint(piece, end).distance_to(&r);
    if move_d > tolerance.linear() * 50.0 {
        let budget = 0.1 * tolerance.linear();
        let source = piece.clone();
        // Keep the piece's parameter domain: downstream bookkeeping
        // (window t ranges, node parameters, closure flags) reads it.
        match reauthor_moved_end(&source.curve_3d, end, r, &|p: &Point3| *p, budget) {
            Some(fitted) => piece.curve_3d = fitted,
            None => set_cp(&mut piece.curve_3d, r),
        }
        for (uv_curve, src_uv, surf) in [
            (&mut piece.curve_uv1, &source.curve_uv1, surf_a),
            (&mut piece.curve_uv2, &source.curve_uv2, surf_b),
        ] {
            let range = src_uv.parameter_range();
            let near = src_uv.point_at(if end { range.1 } else { range.0 });
            let Some((nu, nv)) = project_point_to_uv_near(surf, &r, near.x, near.y) else {
                continue;
            };
            let (nu, nv) = unwrap_toward(surf, (nu, nv), (near.x, near.y));
            let pinned = Point3::new(nu, nv, 0.0);
            let to_space = |q: &Point3| surf.point_at(q.x, q.y);
            match reauthor_moved_end(src_uv, end, pinned, &to_space, budget) {
                Some(fitted) => *uv_curve = fitted,
                None => set_cp(uv_curve, pinned),
            }
        }
        return;
    }
    set_cp(&mut piece.curve_3d, r);
    for (uv_curve, surf) in [
        (&mut piece.curve_uv1, surf_a),
        (&mut piece.curve_uv2, surf_b),
    ] {
        let (t0, t1) = uv_curve.parameter_range();
        let cur = uv_curve.point_at(if end { t1 } else { t0 });
        if let Some((nu, nv)) = project_point_to_uv_near(surf, &r, cur.x, cur.y) {
            let (nu, nv) = unwrap_toward(surf, (nu, nv), (cur.x, cur.y));
            set_cp(uv_curve, Point3::new(nu, nv, 0.0));
        }
    }
}
