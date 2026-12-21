//! Pcurve consistency: every half-edge's pcurve, mapped through its
//! face's surface, runs along its edge — same ends, same sense, same
//! trace.
//!
//! Check 9 measures the edge curve's distance to each adjacent surface
//! only, so a pcurve that disagrees with its edge passed validation
//! while every trim consumer (containment polygons, loop windings,
//! tessellation boundaries) read the pcurve: a moved countersink's
//! sub-arc kept its parent arc's whole pcurve (4.9 off, PK-820), and a
//! bored tube's rim pcurve ran against its edge (58 off, the hole on
//! its cap wound like the outer loop, PK-819).

use crate::error::ValidationError;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

/// The band in units of the edge's tolerance: the stamp with the
/// rounding allowance (contract item 12). Fit accuracy belongs in an
/// honest edge tolerance, which the tolerance policy writes with a
/// margin over the one measure; a deviation past it is a real
/// under-stamp or a pcurve on the wrong curve, sense or span (measured
/// 0.03..58). The old 10x band hid under-stamps.
const PCURVE_BAND_FACTOR: f64 = 1.0 + crate::tolerance::LINEAR_ROUNDING;

impl BRep {
    /// [`ValidationError::PcurveDeviation`] for every half-edge whose
    /// pcurve strays from its edge beyond the edge's band (its own
    /// tolerance, else its face's, else the model's linear tolerance,
    /// times [`PCURVE_BAND_FACTOR`]).
    pub(crate) fn validate_pcurve_consistency_all(&self) -> Vec<ValidationError> {
        let mut errors = Vec::new();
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
            let face_tolerance = self.faces.get(report.face).and_then(|f| f.tolerance);
            let band = edge
                .tolerance
                .or(face_tolerance)
                .unwrap_or_else(|| Tolerance::default().linear())
                .max(1.0e-9 * crate::tuned_scale())
                * PCURVE_BAND_FACTOR;
            let deviation = self.pcurve_band_deviation(half_edge, report.max_deviation);
            if deviation.is_finite() && deviation > band {
                errors.push(ValidationError::PcurveDeviation {
                    half_edge,
                    face: report.face,
                    max_deviation: deviation,
                });
            }
        }
        errors
    }
}

impl BRep {
    /// The deviation a half-edge's pcurve is held to its band by: the
    /// one measure (contract item 6, tolerant-modeling-foundations T4),
    /// the fin's point-set deviation, ends never excused and a trace run
    /// against the half-edge read at matched fractions, the quantity its
    /// stamp was settled from (`fallback`, the directional trace, only
    /// where the fin cannot be measured). The old directional trace read
    /// 1.33e-6 where the image passes 4.9e-7 from the curve (another
    /// stretch of it nearer), refusing a body whose stamp covers its
    /// measure. A closed edge's pcurve must also run along the edge in
    /// the use's own direction with both its ends on the edge's one
    /// vertex: the direction-free trace alone passed a pcurve run against
    /// its edge, which a loop closure leaves when it reverses a pcurve to
    /// close a chart around a mis-wired rim (PK-878: a drilled dome
    /// served three faces inside-out with every validator green). Both
    /// validation and a scale-up's stamps read it (FD3: a screen on the
    /// directional trace missed fins the validator then refused).
    pub(crate) fn pcurve_band_deviation(
        &self,
        half_edge: crate::topology::HalfEdgeHandle,
        fallback: f64,
    ) -> f64 {
        let measured = self
            .fin_measure(half_edge)
            .map_or(fallback, |m| m.deviation);
        let closed = self
            .half_edges
            .get(half_edge)
            .is_some_and(|he| self.edge_is_closed(he.edge));
        if closed {
            measured.max(self.pcurve_end_gap_to_origin(half_edge).unwrap_or(0.0))
        } else {
            measured
        }
    }
}

impl BRep {
    /// Whether `edge` starts and ends at one vertex.
    fn edge_is_closed(&self, edge: crate::topology::EdgeHandle) -> bool {
        let Some(he) = self
            .edges
            .get(edge)
            .and_then(|e| self.half_edges.get(e.half_edge))
        else {
            return false;
        };
        he.mate()
            .and_then(|m| self.half_edges.get(m))
            .is_some_and(|tw| tw.origin == he.origin)
    }

    /// Worst distance from the surface images of `half_edge`'s pcurve
    /// ends to its origin vertex (a closed edge's only vertex).
    fn pcurve_end_gap_to_origin(&self, half_edge: crate::topology::HalfEdgeHandle) -> Option<f64> {
        use crate::geometry::surface::SurfaceEval;
        let he = self.half_edges.get(half_edge)?;
        let pcurve = he.pcurve.as_ref()?;
        let face = self.loops.get(he.loop_)?.face;
        let surface = &self.faces.get(face)?.surface.as_ref()?.geometry;
        let origin = self.vertices.get(he.origin)?.position;
        let image = |t: f64| {
            let q = pcurve.point_at(t);
            surface.point_at(q.x, q.y).distance_to(&origin)
        };
        Some(image(pcurve.t_start).max(image(pcurve.t_end)))
    }
}

#[cfg(test)]
#[path = "pcurve_consistency_tests.rs"]
mod tests;
