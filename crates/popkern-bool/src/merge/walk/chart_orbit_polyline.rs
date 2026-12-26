//! An orbit drawn as one polygon of the chart.
//!
//! A face may cross its chart's cut with no seam edge there (a slit
//! dissolved because both its sides were one face). The runs beyond the
//! cut are then drawn a whole turn over from the runs they join, and the
//! polygon read as drawn is not the region: each jump adds a period times
//! its height to the area (a kept lens of 0.51 read -1.63, was filed as a
//! hole of the piece round it, and took that piece's hole with it: the
//! common of a ball, a dome and a ball served 5.97 for 0.94, corpus SW-X3
//! 11744). Such a run is drawn beside the run before it. A jump at a
//! chart's pole is no such crossing: the polygon runs along the pole's row
//! there, and a whole ball's boundary is its chart's rectangle.

use super::ChartPolyline;
use crate::merge::graph::IntersectionGraph;
use crate::merge::walk::chart_subdivision::FaceChartSubdivision;

/// The orbit's chart polyline: the uv points of each half-edge's
/// embedding in walk order, a run across the cut beside its neighbours
/// (module doc).
pub(in crate::merge::walk) fn orbit_polyline(
    sub: &FaceChartSubdivision,
    graph: &IntersectionGraph,
    orbit: &[usize],
) -> ChartPolyline {
    let runs: Vec<(&[(f64, f64)], bool)> = orbit
        .iter()
        .filter_map(|h| {
            let from_singular = sub
                .singular_nodes
                .contains_key(&graph.half_edges[*h].origin);
            Some((sub.embeddings.get(h)?.uv.as_slice(), from_singular))
        })
        .collect();
    joined(&runs, sub.u_period)
}

/// `runs` (each with whether it leaves a pole) end to end, their shared
/// junction points once. As drawn where the turns put in do not cancel
/// round the loop: it winds round the period.
fn joined(runs: &[(&[(f64, f64)], bool)], u_period: Option<f64>) -> ChartPolyline {
    let turns_before = |k: usize| -> f64 {
        let (run, from_singular) = runs[k];
        let (before, _) = runs[(k + runs.len() - 1) % runs.len()];
        match (u_period, before.last(), run.first()) {
            (Some(p), Some(a), Some(b)) if !from_singular => ((a.0 - b.0) / p).round(),
            _ => 0.0,
        }
    };
    let turns: Vec<f64> = (0..runs.len()).map(turns_before).collect();
    let cancel = turns.iter().sum::<f64>() == 0.0;
    let mut shift = 0.0;
    let mut out: ChartPolyline = Vec::new();
    for (k, (run, _)) in runs.iter().enumerate() {
        if let (true, true, Some(p)) = (k > 0, cancel, u_period) {
            shift += turns[k] * p;
        }
        let skip = usize::from(!out.is_empty());
        out.extend(run.iter().skip(skip).map(|&(u, v)| (u + shift, v)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::polyline_shoelace;
    use super::joined;
    use std::f64::consts::{PI, TAU};

    /// A region across the cut with no seam edge there is drawn whole.
    /// Recorded failing state: as drawn it wound backward (-5.0).
    #[test]
    fn a_region_crossing_the_cut_is_drawn_whole() {
        let right = [(0.0, 1.0), (0.2, 1.0), (0.2, 2.0), (0.0, 2.0)];
        let left = [(TAU, 2.0), (TAU - 0.2, 2.0), (TAU - 0.2, 1.0), (TAU, 1.0)];
        let polygon = joined(&[(&right, false), (&left, false)], Some(TAU));
        assert!((polyline_shoelace(&polygon) - 0.4).abs() < 1e-12);
        assert!(polyline_shoelace(&[right, left].concat()) < 0.0);
    }

    /// A whole ball's boundary, up its seam and down again, is its
    /// chart's rectangle: the jumps are at the poles.
    #[test]
    fn a_whole_ball_s_boundary_keeps_its_singular_rows() {
        let seam = |u: f64| (0..=64).map(move |k| (u, PI * f64::from(k) / 64.0));
        let up: Vec<_> = seam(TAU).collect();
        let down: Vec<_> = seam(0.0).rev().collect();
        let area = polyline_shoelace(&joined(&[(&up, true), (&down, true)], Some(TAU)));
        // The junction points drawn once leave out a corner at each pole.
        assert!((area - TAU * PI).abs() < 0.02 * TAU * PI, "{area}");
    }

    /// A rim round the period stays as drawn.
    #[test]
    fn a_rim_round_the_period_stays_as_drawn() {
        let rim: Vec<(f64, f64)> = (0..=8).map(|k| (TAU * f64::from(k) / 8.0, 1.0)).collect();
        assert_eq!(joined(&[(&rim, false)], Some(TAU)), rim);
    }
}
