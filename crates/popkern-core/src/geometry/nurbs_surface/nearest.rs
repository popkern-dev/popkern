//! The nearest point of a free-form surface: a search from seeds, then the
//! spans that may still hold something nearer.
//!
//! The seeds stand at the middles of the knot spans, and a flat base may be
//! one span from its rim to the pole at its centre. A point of one was
//! walked to the chart's edge and held there, 0.27 off, and read that far
//! from the surface it lay on (corpus CR-V 16184: a curve of the cut passed
//! for the rim between the same two ends, since a curve that far off its
//! faces was allowed as much). A span's control points bound it, so whether
//! another span may hold a nearer point is known, not guessed.

use super::NurbsSurface;
use super::projection_seed_cache::ProjectionSeedField;
use crate::geometry::Point3;
use crate::geometry::surface::{SurfaceEval, closest_point_from_seeds};

/// Most spans searched for one point, the nearest boxes first.
const MOST_SPANS: usize = 16;

impl NurbsSurface {
    /// `foot`, or a nearer point of a span whose box comes nearer to `point`
    /// than `foot` lies.
    pub(super) fn nearer_in_spans(
        &self,
        point: &Point3,
        foot: (f64, f64),
        field: &ProjectionSeedField,
    ) -> (f64, f64) {
        let off = |(u, v): (f64, f64)| self.point_at(u, v).distance_to(point);
        let size = point.x.abs().max(point.y.abs()).max(point.z.abs());
        // Nearer by less than this is the same point.
        let rounding = 64.0 * f64::EPSILON * size;
        let (mut foot, mut best) = (foot, off(foot));
        if best <= crate::resolution::linear() + rounding {
            return foot;
        }
        let reach = |&(lo, hi): &(Point3, Point3)| {
            let gap = |x: f64, lo: f64, hi: f64| (lo - x).max(x - hi).max(0.0);
            let (dx, dy, dz) = (
                gap(point.x, lo.x, hi.x),
                gap(point.y, lo.y, hi.y),
                gap(point.z, lo.z, hi.z),
            );
            (dx * dx + dy * dy + dz * dz).sqrt()
        };
        let boxed = field.span_boxes.iter().map(reach).zip(&field.span_windows);
        let mut near: Vec<_> = boxed.filter(|(d, _)| *d < best - rounding).collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (distance, window) in near.into_iter().take(MOST_SPANS) {
            if distance >= best - rounding {
                break;
            }
            let seeds = self.seeds_within(*window);
            if let Some(found) =
                closest_point_from_seeds(self, point, &seeds, (false, false), REFINED)
                && off(found) < best - rounding
            {
                (foot, best) = (found, off(found));
            }
        }
        foot
    }

    /// Seeds inside one span, closer together the higher its degree.
    fn seeds_within(&self, ((u0, u1), (v0, v1)): ((f64, f64), (f64, f64))) -> Vec<(f64, f64)> {
        let along = |a: f64, b: f64, degree: usize| {
            let n = 2 * degree.max(1);
            (0..=n).map(move |k| a + (b - a) * k as f64 / n as f64)
        };
        along(u0, u1, self.degree_u)
            .flat_map(|u| along(v0, v1, self.degree_v).map(move |v| (u, v)))
            .collect()
    }
}

/// Seeds of a span refined.
const REFINED: usize = 2;

#[cfg(test)]
#[path = "nearest_tests.rs"]
mod tests;
