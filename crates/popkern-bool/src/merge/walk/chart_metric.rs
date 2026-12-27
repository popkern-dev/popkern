//! Angles between chart directions, measured in space.
//!
//! A chart stretched along one parameter folds directions toward it.
//! 1e-3 from a ball's pole the longitude runs a thousand times slower in
//! space than the latitude, and the four arms of a cone touching the ball
//! there, 40 degrees apart, left their node within 0.007 rad of the
//! latitude's line in the chart. Whether two rays leave a node along one
//! tangent is a question about their angle in space.

use std::collections::BTreeMap;

use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::{PortableMath, Vec3};

use super::super::chart_subdivision::FaceChartSubdivision;

/// How a chart's directions lie in the surface's tangent plane at a point:
/// the walk's first parameter runs along the plane's first axis, `along`
/// long per unit; the second runs `shear` along it and `across` beside it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ChartMetric {
    along: f64,
    shear: f64,
    across: f64,
}

impl ChartMetric {
    /// From the first partials `a` and `b` along the walk's parameters;
    /// `None` where they span no plane (a pole).
    fn of(a: Vec3, b: Vec3) -> Option<Self> {
        let along = a.length();
        let across = a.cross(&b).length() / along;
        (along > 0.0 && across > 0.0 && across.is_finite()).then(|| Self {
            along,
            shear: a.dot(&b) / along,
            across,
        })
    }

    /// The angle in space of the ray at `angle` in the chart, both counted
    /// from the first parameter in `[0, 2 pi)`; rays keep their order.
    /// `sigma` is the sign the chart angle was folded by.
    pub(crate) fn angle_in_space(&self, angle: f64, sigma: f64) -> f64 {
        let (across, along) = (angle.psin(), angle.pcos());
        let x = self.along * along + self.shear * sigma * across;
        popkern_core::geometry::chart::ops::reduce(
            (self.across * across).patan2(x),
            std::f64::consts::TAU,
        )
    }
}

/// The metric at each node a run of `sub` starts at, none at a pole.
pub(crate) fn at_nodes(
    sub: &FaceChartSubdivision,
    surface: &SurfaceGeometry,
) -> BTreeMap<usize, ChartMetric> {
    sub.start_bp
        .iter()
        .filter(|(_, bp)| !sub.singular_nodes.contains_key(&bp.node))
        .filter_map(|(he, bp)| {
            let &(a, b) = sub.embeddings.get(he)?.uv.first()?;
            // A transposed chart walks the surface's v as its u.
            let metric = if sub.transposed {
                ChartMetric::of(surface.partial_v(b, a), surface.partial_u(b, a))
            } else {
                ChartMetric::of(surface.partial_u(a, b), surface.partial_v(a, b))
            };
            Some((bp.node, metric?))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_4, PI};

    /// Beside a pole two rays 90 degrees apart in space lie 2e-3 rad apart
    /// in the chart; the angle in space tells them apart, in their order.
    #[test]
    fn rays_folded_together_by_a_stretched_chart_stand_apart_in_space() {
        let metric = ChartMetric::of(Vec3::new(1e-3, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
            .expect("a tangent plane");
        let chart = |space: f64| (space.tan() * 1e-3).atan();
        let (a, b) = (chart(-FRAC_PI_4), chart(FRAC_PI_4));
        assert!(b - a < 0.0021, "tied in the chart: {a} {b}");
        let (low, high) = (metric.angle_in_space(a, 1.0), metric.angle_in_space(b, 1.0));
        assert!((low - 1.75 * PI).abs() < 1e-9, "{low}");
        assert!((high - 0.25 * PI).abs() < 1e-9, "{high}");
    }

    /// Slanted parameters keep the order of the rays, whichever way the
    /// chart is folded.
    #[test]
    fn a_slanted_chart_keeps_the_order_of_its_rays() {
        let metric = ChartMetric::of(Vec3::new(2.0, 0.0, 0.0), Vec3::new(0.9, 0.3, 0.0))
            .expect("a tangent plane");
        for sigma in [1.0, -1.0] {
            let angles: Vec<f64> = (0..64)
                .map(|k| metric.angle_in_space(k as f64 * PI / 32.0, sigma))
                .collect();
            assert!(
                angles.windows(2).all(|w| w[0] < w[1]),
                "{sigma}: {angles:?}"
            );
        }
    }

    #[test]
    fn a_collapsed_row_has_no_metric() {
        assert_eq!(
            ChartMetric::of(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            None
        );
    }
}
