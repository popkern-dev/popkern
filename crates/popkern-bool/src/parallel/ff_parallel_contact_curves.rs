//! Tangent curves traced from the face-pair pass's contacts (W3c,
//! tangency design §4.8): a contact classified `TangentCurve` is traced
//! along the curve (`contact_trace::trace_tangent_curve`), the trace
//! clipped to both faces, and each run that is a line or a circle within
//! the linear tolerance becomes a contact curve, exact. A run neither is
//! left to the general glue's detection until a fit with a bounded
//! deviation lands (the NURBS tangent-curve step).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::geometry::intersection::contact_classify::{ContactScale, SurfaceContactKind};
use popkern_core::geometry::intersection::contact_discovery::SurfaceContact;
use popkern_core::geometry::intersection::contact_trace::trace_tangent_curve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{PortableMath, Vec3};
use popkern_core::topology::{BRep, FaceHandle};

/// One face of a task: its surface, window, body and handle.
pub(super) type FaceSide<'a> = (
    &'a SurfaceGeometry,
    ((f64, f64), (f64, f64)),
    &'a BRep,
    FaceHandle,
);

/// The contact curves of one task: each tangent-curve contact within
/// `reach` traced once (a contact on a curve already traced is skipped),
/// clipped to both faces, its line or circle runs kept.
pub(super) fn contact_curves(
    contacts: &[SurfaceContact],
    (sa, wa, a, fa): FaceSide<'_>,
    (sb, wb, b, fb): FaceSide<'_>,
    scale: ContactScale,
    reach: f64,
) -> Vec<CurveOnEdge> {
    let mut traced: Vec<Vec<Point3>> = Vec::new();
    let mut out = Vec::new();
    for c in contacts {
        if c.gap.abs() > reach
            || !matches!(
                c.classification.kind,
                SurfaceContactKind::TangentCurve { .. }
            )
            || traced.iter().any(|t| {
                t.iter()
                    .any(|p| p.distance_to(&c.point) <= 2.0 * step_of(scale))
            })
        {
            continue;
        }
        let Some(trace) = trace_tangent_curve((sa, wa), (sb, wb), c, scale, step_of(scale)) else {
            continue;
        };
        let on = |p: &Point3| {
            let on_face = |brep: &BRep, f: FaceHandle| {
                brep.face_interior_holds(f, p, reach) || brep.point_near_face_boundary(f, p, reach)
            };
            on_face(a, fa) && on_face(b, fb)
        };
        let whole = trace.closed && trace.points.iter().all(on);
        if whole {
            out.extend(circle_through(&trace.points, true, reach));
        } else {
            for (lo, hi) in runs(&trace.points, &on) {
                let run = &trace.points[lo..=hi];
                let Some(fit) =
                    line_through(run, reach).or_else(|| circle_through(run, false, reach))
                else {
                    continue;
                };
                // The run's ends are samples; the shared stretch ends where
                // a face does, between the last sample on both faces and the
                // next off one: each end is bisected there along the fitted
                // curve (YY-K 3052: a rod's seam lying along the contact
                // line ended at its rims, the imprint up to a trace step
                // short of them, and the two copies never met).
                let before = lo.checked_sub(1).map(|k| trace.points[k]);
                let after = trace.points.get(hi + 1).copied();
                out.push(extend_to_faces(fit, before, after, &on, scale.linear));
            }
        }
        traced.push(trace.points);
    }
    out
}

/// How far apart the points of a trace are, at most.
fn step_of(scale: ContactScale) -> f64 {
    (scale.extent / 64.0).max(10.0 * scale.linear)
}

/// The maximal runs of `points` (two or more) for which `on` holds, as
/// index ranges `(first, last)`.
fn runs(points: &[Point3], on: &impl Fn(&Point3) -> bool) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut start: Option<usize> = None;
    for (k, p) in points.iter().enumerate() {
        match (on(p), start) {
            (true, None) => start = Some(k),
            (false, Some(s)) => {
                out.push((s, k - 1));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = start {
        out.push((s, points.len() - 1));
    }
    out.retain(|&(a, b)| b > a);
    out
}

/// The parameter on `geometry` (a line or a circle) of `q`, near `near`.
fn parameter_of(geometry: &CurveGeometry, q: Point3, near: f64) -> Option<f64> {
    match geometry {
        CurveGeometry::Line { origin, direction } => {
            let len2 = direction.dot(direction);
            (len2 > 0.0).then(|| (q - *origin).dot(direction) / len2)
        }
        CurveGeometry::Circle { center, normal, .. } => {
            let tau = std::f64::consts::TAU;
            let a = circle_angle(*center, *normal, &q);
            Some(a + tau * ((near - a) / tau).round())
        }
        CurveGeometry::Arc { .. }
        | CurveGeometry::Ellipse { .. }
        | CurveGeometry::Parabola { .. }
        | CurveGeometry::Hyperbola { .. }
        | CurveGeometry::Nurbs(_) => None,
    }
}

/// `fit` with each end moved from its sample out toward the next sample
/// off a face (`before` and `after` the run, whichever end each lies
/// beyond), bisected along the curve until the step is within `linear`.
fn extend_to_faces(
    mut fit: CurveOnEdge,
    before: Option<Point3>,
    after: Option<Point3>,
    on: &impl Fn(&Point3) -> bool,
    linear: f64,
) -> CurveOnEdge {
    use popkern_core::geometry::curve::CurveEval;
    let geometry = fit.geometry.clone();
    let bisect = |t_in: f64, t_out: f64| {
        let (mut a, mut b) = (t_in, t_out);
        for _ in 0..60 {
            if geometry.point_at(a).distance_to(&geometry.point_at(b)) <= linear {
                break;
            }
            let m = 0.5 * (a + b);
            if on(&geometry.point_at(m)) {
                a = m;
            } else {
                b = m;
            }
        }
        a
    };
    // A circle's arc may run its parameter either way along the run: each
    // neighbour extends the end it lies beyond.
    for q in [before, after].into_iter().flatten() {
        let (p0, p1) = (geometry.point_at(fit.t_start), geometry.point_at(fit.t_end));
        let near = if q.distance_to(&p0) <= q.distance_to(&p1) {
            fit.t_start
        } else {
            fit.t_end
        };
        match parameter_of(&geometry, q, near) {
            Some(t) if t < fit.t_start => fit.t_start = bisect(fit.t_start, t),
            Some(t) if t > fit.t_end => fit.t_end = bisect(fit.t_end, t),
            _ => {}
        }
    }
    fit
}

/// The run as a segment between its ends, when every point lies within
/// `reach` of it.
fn line_through(run: &[Point3], reach: f64) -> Option<CurveOnEdge> {
    let (p0, p1) = (*run.first()?, *run.last()?);
    let d = (p1 - p0).normalized()?;
    run.iter()
        .all(|p| {
            let w = *p - p0;
            (w - d * w.dot(&d)).length() <= reach
        })
        .then(|| CurveOnEdge::line_segment(p0, p1, reach))
        .flatten()
}

/// The run as an arc of the circle through its first, middle and last
/// points (the whole circle when `closed`), when every point lies within
/// `reach` of it.
fn circle_through(run: &[Point3], closed: bool, reach: f64) -> Option<CurveOnEdge> {
    if run.len() < 3 {
        return None;
    }
    let (a, b, c) = (run[0], run[run.len() / 2], run[run.len() - 1]);
    let (ab, ac) = (b - a, c - a);
    let normal = ab.cross(&ac);
    let n2 = normal.dot(&normal);
    if n2 <= 1e-24 {
        return None;
    }
    // Circumcentre of a, b, c.
    let to_centre =
        (ac.cross(&normal) * ab.dot(&ab) + normal.cross(&ab) * ac.dot(&ac)) * (0.5 / n2);
    let centre = a + to_centre;
    let radius = to_centre.length();
    let n = normal.normalized()?;
    let fits = run.iter().all(|p| {
        let w = *p - centre;
        let off_plane = w.dot(&n);
        let in_plane = (w - n * off_plane).length();
        off_plane.abs() <= reach && (in_plane - radius).abs() <= reach
    });
    if !fits {
        return None;
    }
    if closed {
        return Some(CurveOnEdge {
            geometry: CurveGeometry::Circle {
                center: centre,
                normal: n,
                radius,
            },
            t_start: 0.0,
            t_end: std::f64::consts::TAU,
        });
    }
    let angle = |p: &Point3| -> f64 { circle_angle(centre, n, p) };
    let (t0, t_mid, t1) = (angle(&a), angle(&b), angle(&c));
    // The arc from a through b to c, its parameters increasing.
    let span = |from: f64, to: f64| {
        popkern_core::geometry::chart::ops::forward_offset(to, from, std::f64::consts::TAU)
    };
    let (start, end) = if span(t0, t_mid) <= span(t0, t1) {
        (t0, t0 + span(t0, t1))
    } else {
        (t1, t1 + span(t1, t0))
    };
    Some(CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center: centre,
            normal: n,
            radius,
        },
        t_start: start,
        t_end: end,
    })
}

/// The circle parameter of `p` on the circle about `centre` with normal
/// `n`, read as `CurveGeometry::Circle` reads it.
fn circle_angle(centre: Point3, n: Vec3, p: &Point3) -> f64 {
    let probe = CurveGeometry::Circle {
        center: centre,
        normal: n,
        radius: 1.0,
    };
    use popkern_core::geometry::curve::CurveEval;
    let x = probe.point_at(0.0) - centre;
    let y = probe.point_at(std::f64::consts::FRAC_PI_2) - centre;
    let w = *p - centre;
    w.dot(&y).patan2(w.dot(&x))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A contact line sampled every 0.1 on a stretch both faces hold for
    /// x in [0.03, 0.97]: the curve made from its samples ends where the
    /// faces do, within the tolerance, not at the samples 0.1 and 0.9
    /// (recorded failing state: the run's sample ends were kept, and a
    /// seam lying along the line never met the imprint's ends).
    #[test]
    fn a_contact_line_ends_where_the_faces_do() {
        let linear = 1e-6;
        let on = |p: &Point3| (0.03..=0.97).contains(&p.x);
        let points: Vec<Point3> = (0..=10)
            .map(|k| Point3::new(k as f64 * 0.1, 0.0, 0.0))
            .collect();
        let found = runs(&points, &on);
        assert_eq!(found, vec![(1, 9)]);
        let (lo, hi) = found[0];
        let fit = line_through(&points[lo..=hi], linear).expect("line");
        let fit = extend_to_faces(fit, Some(points[0]), Some(points[10]), &on, linear);
        use popkern_core::geometry::curve::CurveEval;
        let (a, b) = (
            fit.geometry.point_at(fit.t_start),
            fit.geometry.point_at(fit.t_end),
        );
        assert!((a.x - 0.03).abs() <= 2.0 * linear, "{a:?}");
        assert!((b.x - 0.97).abs() <= 2.0 * linear, "{b:?}");
    }
}
