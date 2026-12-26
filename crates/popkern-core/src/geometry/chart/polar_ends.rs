//! An edge that runs to a singular row of its face's chart: the azimuth its
//! end has there, and its line down one meridian.

use crate::geometry::curve::{CurveEval, CurveOnEdge};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{NurbsCurve, Point3};
use crate::tolerance::Tolerance;

use super::descriptor::ChartDescriptor;
use super::ops::singular_point_near;

/// Whether a chart point lies at a singular row collapsing u, asked of the
/// chart service in space within a reach of 1e-4 of the edge's interior
/// `|S_u|` (its distance from the axis on a surface of revolution: a
/// projected end lands ~1e-6 of it off the row, PK-860), never under the
/// linear tolerance. `quarter_samples` are the edge's interior samples
/// `(t, u, v)`. Read by the linear tolerance alone, a ball's edge ending
/// 1e-4 off its pole kept an arbitrary azimuth and the loop tore.
fn end_at_singular_row(
    surface: &SurfaceGeometry,
    quarter_samples: &[(f64, f64, f64)],
) -> impl Fn(f64, f64) -> bool {
    let tolerance = &Tolerance::default();
    let du_in = quarter_samples
        .iter()
        .map(|&(_, u, v)| surface.partial_u(u, v).length())
        .fold(0.0_f64, f64::max);
    let reach = (1.0e-4 * du_in).max(tolerance.linear());
    let descriptor = ChartDescriptor::of(surface, tolerance);
    let surface = surface.clone();
    move |u, v| {
        singular_point_near(&descriptor, &surface.point_at(u, v), reach)
            .is_some_and(|(_, collapses_u)| collapses_u)
    }
}

/// How far inside an edge its azimuth at a pole is read, in tolerances:
/// a curve may pass the pole by one.
const LIMIT_REACH: f64 = 100.0;

/// The u of an edge's `ends` with each that lies at a pole given the
/// curve's limit there, on the branch of the interior samples `quarters`
/// `(fraction, u, v)`; `None` where neither end is at one.
///
/// A meridian keeps its own: the line down it traces the edge
/// (`line_holds`). Else the limit is the direction the curve arrives from,
/// read inside the edge, by [`LIMIT_REACH`] tolerances or a thousandth of
/// it. A quarter sample's azimuth is not it where the curve swings round
/// the pole (a dome rim through the pole snapped its end half a turn off,
/// 0.41 out of r 10; PK-646), nor is one read closer than the curve comes
/// to the pole: a millimetre of seam passing it by 1e-9 was read 1e-10
/// short of it, a quarter turn off, and fitted with 12289 points winding 23
/// turns (corpus ST-V 8872). Analytic poles only: a NURBS chart's
/// collapsed row is ill conditioned beside it (the pyramid3 apex cap lost
/// its G1 rim), so an end there takes the nearest sample's.
pub(crate) fn polar_azimuths(
    (surface, curve): (&SurfaceGeometry, &CurveOnEdge),
    (t_lo, t_hi): (f64, f64),
    quarters: &[(f64, f64, f64)],
    [start, end]: [(f64, f64); 2],
    line_holds: &dyn Fn((f64, f64), (f64, f64)) -> bool,
) -> Option<(f64, f64)> {
    let (&(_, first, _), &(_, last, _)) = (quarters.first()?, quarters.last()?);
    let at_pole = end_at_singular_row(surface, quarters);
    let polar = [at_pole(start.0, start.1), at_pole(end.0, end.1)];
    if polar == [false, false] {
        return None;
    }
    let along = |us: f64, ue: f64| {
        (
            if polar[0] { us } else { start.0 },
            if polar[1] { ue } else { end.0 },
        )
    };
    let analytic = match surface {
        SurfaceGeometry::Sphere { .. } | SurfaceGeometry::Cone { .. } => true,
        SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => false,
    };
    let own = along(first, last);
    if !analytic || line_holds((own.0, start.1), (own.1, end.1)) {
        return Some(own);
    }
    let point = |f: f64| curve.geometry.point_at(t_lo + (t_hi - t_lo) * f);
    let length: f64 = [0.0, 0.25, 0.5, 0.75, 1.0]
        .windows(2)
        .map(|w| point(w[0]).distance_to(&point(w[1])))
        .sum();
    let reach = LIMIT_REACH * Tolerance::default().linear() / length;
    let inside = if reach.is_finite() {
        reach.clamp(1.0e-7, 1.0e-3)
    } else {
        1.0e-3
    };
    let period = ChartDescriptor::evaluation_periods_of(surface).0;
    let limit = |fraction: f64, reference: f64| {
        project_point_to_uv(surface, &point(fraction)).map_or(reference, |(u, _)| match period {
            Some(p) if p > 0.0 => u - ((u - reference) / p).round() * p,
            _ => u,
        })
    };
    Some(along(limit(inside, first), limit(1.0 - inside, last)))
}

/// The straight pcurve of a curve that runs to a pole down one meridian:
/// `None` where no end is at a pole, or where the line does not trace the
/// curve (`holds`). Read point by point, a
/// curve passing the pole by less than the tolerance turns a quarter turn
/// at its very end, and a fit through that turn winds.
pub(crate) fn polar_line(
    surface: &SurfaceGeometry,
    curve: &CurveOnEdge,
    range: (f64, f64),
    holds: &dyn Fn((f64, f64), (f64, f64)) -> bool,
) -> Option<NurbsCurve> {
    let period = ChartDescriptor::evaluation_periods_of(surface).0;
    let mut near: Option<f64> = None;
    let mut uv = |f: f64| {
        let p = curve.geometry.point_at(range.0 + (range.1 - range.0) * f);
        let (u, v) = project_point_to_uv(surface, &p)?;
        let u = match (near, period) {
            (Some(n), Some(p)) if p > 0.0 => u - ((u - n) / p).round() * p,
            _ => u,
        };
        near = Some(u);
        Some((u, v))
    };
    let mut quarters = Vec::with_capacity(3);
    for f in [0.25, 0.5, 0.75] {
        let (u, v) = uv(f)?;
        quarters.push((f, u, v));
    }
    let (end, start) = (uv(1.0)?, uv(0.0)?);
    let (us, ue) = polar_azimuths((surface, curve), range, &quarters, [start, end], holds)?;
    let (a, b) = ((us, start.1), (ue, end.1));
    holds(a, b).then(|| NurbsCurve {
        degree: 1,
        knots: vec![range.0, range.0, range.1, range.1],
        control_points: vec![Point3::new(a.0, a.1, 0.0), Point3::new(b.0, b.1, 0.0)],
        weights: vec![1.0, 1.0],
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Vec3;
    use crate::geometry::curve::CurveGeometry;

    /// A meridian arc passing a ball's pole by 1e-9, as a circle fitted to a
    /// seam does, ends there on its own meridian. Recorded failing state: a
    /// quarter turn off it (corpus ST-V 8872).
    #[test]
    fn a_meridian_beside_the_pole_ends_on_itself() {
        let radius = 1.4;
        let ball = SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius,
        };
        let off = 1.0e-9;
        let arc = CurveOnEdge {
            geometry: CurveGeometry::Ellipse {
                center: Point3::new(0.0, off, 0.0),
                u_basis: Vec3::new(radius, 0.0, 0.0),
                v_basis: Vec3::new(0.0, 0.0, radius),
                start_angle: 0.0,
                end_angle: std::f64::consts::PI,
            },
            t_start: 0.0,
            t_end: std::f64::consts::PI,
        };
        let quarter = std::f64::consts::FRAC_PI_2;
        let range = (quarter - 7.2e-4, quarter);
        let uv = |f: f64| {
            let p = arc.geometry.point_at(range.0 + (range.1 - range.0) * f);
            project_point_to_uv(&ball, &p).expect("on the ball")
        };
        let quarters: Vec<_> = [0.25, 0.5, 0.75].map(|f| (f, uv(f).0, uv(f).1)).to_vec();
        let ends = [uv(0.0), uv(1.0)];
        assert!(ends[1].1 < 1e-8, "not at the pole: {ends:?}");
        for holds in [true, false] {
            let (_, u) = polar_azimuths((&ball, &arc), range, &quarters, ends, &|_, _| holds)
                .expect("polar");
            assert!((u - quarters[2].1).abs() < 0.01, "{u} for {quarters:?}");
        }
        let traces = |a: (f64, f64), b: (f64, f64)| {
            (0..=8).all(|k| {
                let f = f64::from(k) / 8.0;
                let on = ball.point_at(a.0 + f * (b.0 - a.0), a.1 + f * (b.1 - a.1));
                let at = arc.geometry.point_at(range.0 + f * (range.1 - range.0));
                on.distance_to(&at) <= 1.0e-8
            })
        };
        let line = polar_line(&ball, &arc, range, &traces).expect("one meridian");
        let (a, b) = (line.control_points[0], line.control_points[1]);
        assert!((a.x - b.x).abs() < 0.01 && b.y < 1e-8, "{a:?} {b:?}");
    }
}
