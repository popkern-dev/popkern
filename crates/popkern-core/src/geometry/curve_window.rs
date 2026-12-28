//! Nearest points over one window of a curve.

use super::CurveEval;
use crate::geometry::Point3;

/// The closest point over the window `[t0, t1]` only (an edge's own
/// window, which may lie on another period than the curve's declared
/// range): the curve's own search where its kind has one, else the best of
/// dense samples, polished by Newton steps clamped to the window. For many points on one window, [`WindowProjection`].
pub fn closest_point_in_window(curve: &dyn CurveEval, point: &Point3, t0: f64, t1: f64) -> f64 {
    WindowProjection::new(curve, t0, t1).closest(point)
}

/// Nearest-point queries over one window of a curve, its seed samples
/// evaluated once.
pub struct WindowProjection<'a> {
    curve: &'a dyn CurveEval,
    window: (f64, f64),
    samples: Vec<(f64, Point3)>,
}

impl<'a> WindowProjection<'a> {
    /// Seed samples over the window (its ends in either order).
    const SAMPLES: usize = 64;

    /// Sample `curve` over `[t0, t1]`.
    pub fn new(curve: &'a dyn CurveEval, t0: f64, t1: f64) -> Self {
        let (t0, t1) = (t0.min(t1), t0.max(t1));
        let samples = (0..=Self::SAMPLES)
            .map(|k| {
                let t = t0 + (t1 - t0) * k as f64 / Self::SAMPLES as f64;
                (t, curve.point_at(t))
            })
            .collect();
        Self {
            curve,
            window: (t0, t1),
            samples,
        }
    }

    /// A distance the window comes no nearer `point` than, from the seed
    /// samples alone: the nearest one's less the longest step between two,
    /// which no place between them stands farther from both than.
    pub fn no_nearer_than(&self, point: &Point3) -> f64 {
        let steps = self.samples.windows(2);
        let longest = steps.map(|w| w[0].1.distance_to(&w[1].1));
        let nearest = self.samples.iter().map(|(_, p)| p.distance_to(point));
        nearest.fold(f64::INFINITY, f64::min) - longest.fold(0.0, f64::max)
    }

    /// The parameter in the window nearest `point`.
    pub fn closest(&self, point: &Point3) -> f64 {
        if let Some(t) = self.curve.closest_point_between(point, self.window) {
            return t;
        }
        let (t0, t1) = self.window;
        let dist = |t: f64| self.curve.point_at(t).distance_to(point);
        let polish = |mut t: f64| -> (f64, f64) {
            let mut here = dist(t);
            for _ in 0..30 {
                let diff = self.curve.point_at(t) - *point;
                let d1 = self.curve.derivative_at(t, 1);
                let fp = d1.dot(&d1) + diff.dot(&self.curve.derivative_at(t, 2));
                if fp.abs() < 1e-30 {
                    break;
                }
                let next = (t - diff.dot(&d1) / fp).clamp(t0, t1);
                let there = dist(next);
                if there > here {
                    break;
                }
                let done = (next - t).abs() < 1e-12;
                (t, here) = (next, there);
                if done {
                    break;
                }
            }
            (here, t)
        };
        // Seeds: the three best samples and both window ends. On a closed
        // edge a point just past the start ties with the end, whose Newton
        // step clamps there: the start's does not.
        let mut sampled: Vec<(f64, f64)> = self
            .samples
            .iter()
            .map(|(t, p)| (p.distance_to(point), *t))
            .collect();
        sampled.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut seeds: Vec<f64> = sampled.iter().take(3).map(|&(_, t)| t).collect();
        seeds.extend([t0, t1]);
        seeds
            .into_iter()
            .map(polish)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or(t0, |(_, t)| t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::{CurveGeometry, Vec3};

    #[test]
    fn a_window_is_no_nearer_than_its_bound() {
        let ring = CurveGeometry::Circle {
            center: Point3::new(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
            radius: 2.0,
        };
        let window = WindowProjection::new(&ring, 0.3, 4.0);
        for k in 0..50 {
            let a = 0.13 * f64::from(k);
            for r in [0.0, 1.9, 2.0, 2.3, 30.0] {
                let p = Point3::new(r * a.cos(), r * a.sin(), 0.1);
                let off = ring.point_at(window.closest(&p)).distance_to(&p);
                let bound = window.no_nearer_than(&p);
                assert!(bound <= off && off - bound < 0.13, "{bound} for {off}");
            }
        }
    }
}
