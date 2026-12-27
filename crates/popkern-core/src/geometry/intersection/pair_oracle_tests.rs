//! Points two surfaces share, found without the code under test: one
//! surface's chart lines are walked and each change of side of the other is
//! closed in on. For the tests of every pair.

use super::surface_surface::{SurfaceSurfaceIntersection, intersect_surfaces};
use crate::geometry::analytic_surfaces::analytic_signed_distance;
use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use std::f64::consts::TAU;

pub(super) type Window = ((f64, f64), (f64, f64));

/// Numbers in `[0, 1)`, the same each run.
pub(super) struct Draw(u64);

impl Draw {
    pub(super) fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }

    pub(super) fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    pub(super) fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    pub(super) fn direction(&mut self) -> Vec3 {
        loop {
            let v = Vec3::new(
                self.between(-1.0, 1.0),
                self.between(-1.0, 1.0),
                self.between(-1.0, 1.0),
            );
            if v.length() > 0.1 && v.length() < 1.0 {
                return v.normalized().expect("not zero");
            }
        }
    }

    pub(super) fn point(&mut self, within: f64) -> Point3 {
        Point3::new(0.0, 0.0, 0.0) + self.direction() * (within * self.unit())
    }
}

/// Whether `p` lies in the surface's window, a little inside its edges.
fn inside(surface: &SurfaceGeometry, ((u0, u1), (v0, v1)): Window, p: Point3) -> bool {
    let Some((u, v)) = project_point_to_uv(surface, &p) else {
        return false;
    };
    let edge = 1e-6 * (v1 - v0);
    let round = u1 - u0 >= TAU - 1e-9;
    (round || (u > u0 && u < u1)) && v > v0 + edge && v < v1 - edge
}

/// Points of both surfaces in both windows, from `lines` lines each way of
/// the first's chart.
pub(super) fn shared_points(
    (walked, window): (&SurfaceGeometry, Window),
    (other, other_window): (&SurfaceGeometry, Window),
    lines: usize,
) -> Vec<Point3> {
    let ((u0, u1), (v0, v1)) = window;
    let mut out = Vec::new();
    for along_u in [false, true] {
        for i in 0..lines {
            let across = (i as f64 + 0.417) / lines as f64;
            let at = |x: f64| {
                let (a, b) = if along_u { (x, across) } else { (across, x) };
                walked.point_at(u0 + (u1 - u0) * a, v0 + (v1 - v0) * b)
            };
            let side = |x: f64| analytic_signed_distance(other, &at(x)).expect("analytic");
            let n = 256;
            for k in 0..n {
                let (mut lo, mut hi) = (k as f64 / n as f64, (k + 1) as f64 / n as f64);
                let (a, b) = (side(lo), side(hi));
                if a * b >= 0.0 {
                    continue;
                }
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if side(mid) * a > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let p = at(0.5 * (lo + hi));
                if inside(other, other_window, p) {
                    out.push(p);
                }
            }
        }
    }
    out
}

/// The furthest any of `points` lies from the nearest curve.
pub(super) fn furthest_from_curves(points: &[Point3], found: &[SurfaceSurfaceIntersection]) -> f64 {
    let curves: Vec<_> = found
        .iter()
        .filter_map(|i| match i {
            SurfaceSurfaceIntersection::Curve(c) => Some(&c.curve_3d),
            SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
        })
        .collect();
    const STEPS: usize = 1000;
    let laid: Vec<Vec<Point3>> = curves
        .iter()
        .map(|c| {
            let (a, b) = c.parameter_range();
            let at = |k: usize| c.point_at(a + (b - a) * k as f64 / STEPS as f64);
            (0..=STEPS).map(at).collect()
        })
        .collect();
    let nearest = |p: &Point3| {
        let on = |(c, laid): (&&crate::geometry::NurbsCurve, &Vec<Point3>)| {
            let chord = |k: usize| {
                let (d, x) = (laid[k + 1] - laid[k], *p - laid[k]);
                let s = (x.dot(&d) / d.dot(&d).max(1e-300)).clamp(0.0, 1.0);
                (x - d * s).length()
            };
            let k = (0..STEPS).min_by(|&i, &j| chord(i).total_cmp(&chord(j)));
            let (a, b) = c.parameter_range();
            let step = (b - a) / STEPS as f64;
            let start = a + step * k.unwrap_or(0) as f64;
            let (mut lo, mut hi) = ((start - step).max(a), (start + 2.0 * step).min(b));
            let away = |t: f64| c.point_at(t).distance_to(p);
            for _ in 0..60 {
                let (x, y) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if away(x) < away(y) {
                    hi = y;
                } else {
                    lo = x;
                }
            }
            away(0.5 * (lo + hi))
        };
        curves
            .iter()
            .zip(&laid)
            .map(on)
            .fold(f64::INFINITY, f64::min)
    };
    points.iter().map(nearest).fold(0.0, f64::max)
}

/// Where two surfaces meet over their windows, by the table.
pub(crate) fn met(
    (a, wa): (&SurfaceGeometry, Window),
    (b, wb): (&SurfaceGeometry, Window),
    tolerance: &Tolerance,
) -> Vec<SurfaceSurfaceIntersection> {
    intersect_surfaces(a, wa.0, wa.1, b, wb.0, wb.1, tolerance)
        .expect("met")
        .intersections
}
