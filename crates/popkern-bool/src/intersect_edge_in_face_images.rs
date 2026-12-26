//! An edge's image on the chart of a face it lies in: exact on a plane, the
//! edge's own pcurve on a face it bounds, fitted on any other.

use popkern_core::geometry::Point3;
use popkern_core::geometry::chart_pcurve::fit_chart_pcurve;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

/// Samples for a uv image that is not an exact projection.
const UV_SAMPLES: usize = 32;

/// A 3D NURBS curve's uv image on a plane: the plane chart is affine,
/// so projecting the control points (same knots, same weights) is the
/// exact image.
pub(super) fn plane_image(surf: &SurfaceGeometry, c: &NurbsCurve) -> Option<NurbsCurve> {
    let SurfaceGeometry::Plane {
        origin,
        u_axis,
        v_axis,
        ..
    } = surf
    else {
        return None;
    };
    Some(NurbsCurve {
        degree: c.degree,
        knots: c.knots.clone(),
        control_points: c
            .control_points
            .iter()
            .map(|p| {
                let d = *p - *origin;
                Point3::new(d.dot(u_axis), d.dot(v_axis), 0.0)
            })
            .collect(),
        weights: c.weights.clone(),
    })
}

/// The curve's image on the curved face `f`, on the branch of its chart the
/// face's own trims lie on.
pub(super) fn chart_image(
    y: &BRep,
    f: FaceHandle,
    surf: &SurfaceGeometry,
    c: &NurbsCurve,
    tolerance: &Tolerance,
) -> Option<NurbsCurve> {
    use popkern_core::geometry::chart::{ChartDescriptor, ops::shift_toward};
    let range = c.parameter_range();
    let mut uv = fit_chart_pcurve(surf, c, range, tolerance)?;
    let start = y.loops.get(y.faces.get(f)?.outer_loop)?.half_edge;
    let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
    let mut he = start;
    for _ in 0..=y.half_edges.len() {
        let fin = y.half_edges.get(he)?;
        if let Some(pc) = fin.pcurve.as_ref() {
            for s in [0.0, 0.5, 1.0] {
                let q = pc.point_at(pc.t_start + s * (pc.t_end - pc.t_start));
                lo = (lo.0.min(q.x), lo.1.min(q.y));
                hi = (hi.0.max(q.x), hi.1.max(q.y));
            }
        }
        he = fin.next;
        if he == start {
            break;
        }
    }
    let middle = uv.point_at(0.5 * (range.0 + range.1));
    let to = (0.5 * (lo.0 + hi.0), 0.5 * (lo.1 + hi.1));
    let (du, dv) = shift_toward(
        &ChartDescriptor::of(surf, tolerance),
        (middle.x, middle.y),
        to,
    );
    for p in &mut uv.control_points {
        *p = Point3::new(p.x + du, p.y + dv, p.z);
    }
    Some(uv)
}

/// The edge's own pcurve on `g` (half-edge `he`), resampled on the 3D
/// curve's parameter and verified to image the curve within
/// tolerance; `None` when it does not.
pub(super) fn pcurve_image(
    x: &BRep,
    he: HalfEdgeHandle,
    surf: &SurfaceGeometry,
    c: &popkern_core::geometry::CurveGeometry,
    (w0, w1): (f64, f64),
    (t0, t1): (f64, f64),
    tolerance: &Tolerance,
) -> Option<NurbsCurve> {
    let pc = x.half_edges.get(he)?.pcurve.as_ref()?;
    let start = c.point_at(w0);
    // The pcurve spans the whole edge window, either way along it.
    let at = |s: f64| pc.point_at(pc.t_start + s * (pc.t_end - pc.t_start));
    let image = |q: Point3| surf.point_at(q.x, q.y);
    let forward = image(at(0.0)).distance_to(&start) <= image(at(1.0)).distance_to(&start);
    let uv_at = |t: f64| {
        let s = (t - w0) / (w1 - w0);
        if forward { at(s) } else { at(1.0 - s) }
    };
    let n = if c.is_line() { 1 } else { UV_SAMPLES };
    let params: Vec<f64> = (0..=n)
        .map(|k| t0 + (t1 - t0) * k as f64 / n as f64)
        .collect();
    let pts: Vec<Point3> = params
        .iter()
        .map(|&t| {
            let q = uv_at(t);
            Point3::new(q.x, q.y, 0.0)
        })
        .collect();
    // The polyline's image must follow the 3D curve, at its samples and
    // between them.
    for k in 0..n {
        for s in [0.0, 0.5] {
            let t = params[k] + s * (params[k + 1] - params[k]);
            let q = pts[k] + (pts[k + 1] - pts[k]) * s;
            if image(q).distance_to(&c.point_at(t)) > tolerance.linear() {
                return None;
            }
        }
    }
    if image(pts[n]).distance_to(&c.point_at(t1)) > tolerance.linear() {
        return None;
    }
    let mut knots = vec![params[0]];
    knots.extend(params.iter().copied());
    knots.push(params[n]);
    Some(NurbsCurve {
        degree: 1,
        knots,
        control_points: pts,
        weights: vec![1.0; n + 1],
    })
}
