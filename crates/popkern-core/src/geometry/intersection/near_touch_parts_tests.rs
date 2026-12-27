//! The parts of found curves near a place.

use super::*;

/// The parts of `curve` within `reach` of `at`, as points close together.
pub(super) fn parts_near(curve: &CurveOnSurface, at: Point3, reach: f64) -> Vec<Vec<Point3>> {
    fn walk(
        curve: &CurveOnSurface,
        (t0, p0): (f64, Point3),
        (t1, p1): (f64, Point3),
        (at, reach): (Point3, f64),
        out: &mut Vec<Point3>,
    ) {
        let t = 0.5 * (t0 + t1);
        let p = curve.curve_3d.point_at(t);
        let long = p.distance_to(&p0) + p.distance_to(&p1);
        let close = p.distance_to(&at) - long < reach;
        if close && long > 0.02 * reach && t > t0 && t < t1 {
            walk(curve, (t0, p0), (t, p), (at, reach), out);
            walk(curve, (t, p), (t1, p1), (at, reach), out);
        } else {
            out.push(p1);
        }
    }
    let mut knots = curve.curve_3d.knots.clone();
    knots.dedup();
    let mut points = vec![curve.curve_3d.point_at(knots[0])];
    for w in knots.windows(2) {
        for k in 0..8 {
            let t = |k: usize| w[0] + (w[1] - w[0]) * k as f64 / 8.0;
            let ends = (t(k), t(k + 1));
            let (p0, p1) = (
                curve.curve_3d.point_at(ends.0),
                curve.curve_3d.point_at(ends.1),
            );
            walk(curve, (ends.0, p0), (ends.1, p1), (at, reach), &mut points);
        }
    }
    points
        .chunk_by(|p, q| (p.distance_to(&at) < reach) == (q.distance_to(&at) < reach))
        .filter(|c| c[0].distance_to(&at) < reach)
        .map(<[Point3]>::to_vec)
        .collect()
}

/// Parts whose ends meet are one.
pub(super) fn joined(mut parts: Vec<Vec<Point3>>) -> Vec<Vec<Point3>> {
    let one = |p: &Point3, q: &Point3| p.distance_to(q) < 3.0e-8;
    let mut out: Vec<Vec<Point3>> = Vec::new();
    while let Some(mut part) = parts.pop() {
        while let Some(k) = parts.iter().position(|q| {
            let ends = [q[0], q[q.len() - 1]];
            ends.iter()
                .any(|e| one(e, &part[0]) || one(e, &part[part.len() - 1]))
        }) {
            let mut next = parts.swap_remove(k);
            if one(&part[0], &next[0]) || one(&part[0], &next[next.len() - 1]) {
                part.reverse();
            }
            if one(&part[part.len() - 1], &next[next.len() - 1]) {
                next.reverse();
            }
            part.extend(next);
        }
        out.push(part);
    }
    out
}
