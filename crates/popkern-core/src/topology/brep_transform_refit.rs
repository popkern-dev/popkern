//! The imprecision a scale-up carries past its edges' bands, recorded as
//! their tolerances.
//!
//! A uniform scale maps every chart value unchanged while edges and
//! surfaces grow, so whatever the input's construction left between an
//! edge's curve and its faces grows with them: a NURBS torus whose edges
//! sat 9e-7 off its surfaces at unit size sat 9e-4 off at a thousand,
//! past the 1e-5 band of the unscaled tolerance, and every boolean on
//! the scaled body failed validation (generated corpus, scale 1000).
//! Re-fitting the pcurves cannot help (the edge curve itself is off the
//! surface by that much). The scaled body states it: an edge whose
//! pcurve image strays past its band takes the measured deviation as
//! its tolerance, as an import records a fit's accuracy (pcurve
//! consistency validation: fit accuracy belongs in an honest edge
//! tolerance), and the model's imprecision budget grows with the body.
//! An edge's curve ending off its vertex grows the same way: a box split
//! by a NURBS dome kept curve ends 1.2e-9 off their vertices at unit
//! size, 1.2e-6 off at a thousand, past the vertices' 1e-6, and the
//! scaled operand failed closure before any boolean ran (generated
//! corpus W at scale 1000: SW-E 772, WS-I 898, YW-E 1380). The vertex
//! takes the miss (plus its edges' tubes) as its tolerance, as an
//! import records a file's precision there (PK-639); the tolerance
//! policy stamps both.

use crate::geometry::curve::CurveEval;
use crate::tolerance::Tolerance;
use crate::topology::BRep;
use crate::topology::tolerance_policy::Touched;

/// The band in units of an edge's tolerance, as pcurve consistency
/// validation reads it (the stamp with the rounding allowance).
const BAND_FACTOR: f64 = 1.0 + crate::tolerance::LINEAR_ROUNDING;

impl BRep {
    /// After a scale-up (stamps and ceiling already scaled with the
    /// body, `scale_tolerances`): every edge whose pcurve image strays
    /// past its band, and every vertex an edge's curve ends
    /// farther from than its tolerance, is settled by the tolerance
    /// policy (the measured deviation on the edge, the end miss plus the
    /// tube on the vertex).
    pub(super) fn record_scaled_imprecision(&mut self) {
        let mut touched = Touched::default();
        for (half_edge, data) in &self.half_edges {
            if data.pcurve.is_none() {
                continue;
            }
            let Some(edge) = self.edges.get(data.edge) else {
                continue;
            };
            let Some(report) = self.measure_half_edge_pcurve_deviation(half_edge) else {
                continue;
            };
            let own = edge
                .tolerance
                .unwrap_or_else(|| Tolerance::default().linear())
                .max(1.0e-9 * crate::tuned_scale());
            // The validator's own reading (`pcurve_band_deviation`): the
            // directional trace read lower than the fin measure, and a
            // scaled cone's rim passed this screen at 1.5e-8 the
            // validator then refused (FD3, corpus PC-N at a metre).
            let deviation = self.pcurve_band_deviation(half_edge, report.max_deviation);
            if deviation.is_finite() && deviation > own * BAND_FACTOR {
                touched.edges.insert(data.edge);
            }
        }
        for (edge, data) in &self.edges {
            let (Some(c), Some((a, b))) = (data.curve.as_ref(), self.edge_vertices(edge)) else {
                continue;
            };
            let (p0, p1) = (c.geometry.point_at(c.t_start), c.geometry.point_at(c.t_end));
            let (pa, pb) = (self.vertices[a].position, self.vertices[b].position);
            let natural = (pa.distance_to(&p0), pb.distance_to(&p1));
            let swapped = (pa.distance_to(&p1), pb.distance_to(&p0));
            let (da, db) = if natural.0.max(natural.1) <= swapped.0.max(swapped.1) {
                natural
            } else {
                swapped
            };
            for (v, miss) in [(a, da), (b, db)] {
                if miss.is_finite() && miss > self.vertex_tolerance(v) {
                    touched.vertices.insert(v);
                }
            }
        }
        if !touched.is_empty() {
            self.settle_tolerances(&touched);
        }
    }
}

#[cfg(test)]
#[path = "brep_transform_refit_tests.rs"]
mod tests;
