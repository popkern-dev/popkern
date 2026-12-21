//! Per-seam classification, and the scale of the G2 gate.
//!
//! A curvature jump is a length to the power -1: the same seam read in
//! metres jumps a thousand times what it does in millimetres. The G2
//! gate is therefore relative to the bending beside the seam: the
//! median largest principal curvature over each of its two faces, the
//! more bent one (G2 compares the two sides' curvatures, and a flat or
//! unreadable face must not zero the bar). An absolute bar tuned on
//! millimetre parts (0.05 per unit) read a 1.5 mm rim fillet, built in
//! metres, 0.53 /m off (8e-4 of its curvature) and called it G1, while
//! on a 0.02 round it meant 0.1% (FD3 S3). The G0 bar is ten
//! resolutions; the G1 bar, a normal sine, needs no scale.

use popkern_core::geometry::SurfaceEval;
use popkern_core::geometry::certify::SeamCertificate;
use popkern_core::topology::{BRep, FaceHandle};

use super::{ContinuityGates, SeamContinuityRecord};

/// The largest [`blend_curvature_scale`] over `faces`: the bending
/// that scales a corner cap's G2 bar, as a seam between two blend
/// faces reads the more bent one (a flat blend piece, or a face whose
/// chart reads no curvature, must not zero the bar).
pub(crate) fn faces_bending(brep: &BRep, faces: &[FaceHandle]) -> f64 {
    faces
        .iter()
        .map(|&f| blend_curvature_scale(brep, f))
        .fold(0.0, f64::max)
}

/// Samples per parameter direction for [`blend_curvature_scale`].
const SCALE_GRID: usize = 8;

/// The blend face's own bending (1/length): the median, over a grid of
/// cell centres in its parameter box, of the largest principal
/// curvature's magnitude. The median, not the peak: a cap's degenerate
/// corner reads curvature without bound beside it. Zero for a flat
/// face, or when no sample has a curvature.
pub fn blend_curvature_scale(brep: &BRep, face: FaceHandle) -> f64 {
    let Some(surface) = brep
        .faces
        .get(face)
        .and_then(|f| f.surface.as_ref())
        .map(|s| &s.geometry)
    else {
        return 0.0;
    };
    let corners = brep.face_outer_loop_positions(face);
    let ((u0, u1), (v0, v1)) =
        popkern_core::geometry::uv_projection::tight_bounded_parameter_range(&corners, surface);
    let mut readings: Vec<f64> = Vec::with_capacity(SCALE_GRID * SCALE_GRID);
    for i in 0..SCALE_GRID {
        for j in 0..SCALE_GRID {
            let u = u0 + (u1 - u0) * (i as f64 + 0.5) / SCALE_GRID as f64;
            let v = v0 + (v1 - v0) * (j as f64 + 0.5) / SCALE_GRID as f64;
            let surface: &dyn SurfaceEval = surface;
            if let Some((k1, k2)) =
                popkern_core::healing::curvature::principal_curvatures(surface, u, v)
                && k1.is_finite()
                && k2.is_finite()
            {
                readings.push(k1.abs().max(k2.abs()));
            }
        }
    }
    if readings.is_empty() {
        return 0.0;
    }
    readings.sort_by(f64::total_cmp);
    readings[readings.len() / 2]
}

impl SeamContinuityRecord {
    /// The G2 gate for this seam (1/length): the relative bar
    /// [`ContinuityGates::g2_curvature`] times the blend's own bending
    /// beside it ([`Self::curvature_scale`]).
    pub fn g2_gate(&self, gates: &ContinuityGates) -> f64 {
        gates.g2_curvature * self.curvature_scale
    }

    /// `gates` with the G2 bar made absolute for this seam, for the
    /// certifier's targets and decision gates.
    pub fn seam_gates(&self, gates: &ContinuityGates) -> ContinuityGates {
        ContinuityGates {
            g2_curvature: self.g2_gate(gates),
            ..*gates
        }
    }

    /// The certificate, when its upper bounds hold over the whole seam
    /// ([`SeamCertificate::bounds_cover_seam`]).
    pub fn certified(&self) -> Option<&SeamCertificate> {
        self.certificate.as_ref().filter(|c| c.bounds_cover_seam())
    }

    /// Per quantity (gap, sine, curvature): the certified decision
    /// against its gate, `Some(value)` when decided — the upper bound
    /// when it passes (`upper ≤ gate`), the certified lower bound when
    /// it fails (`lower > gate`) — and `None` when the certificate
    /// does not cover the seam or its bounds straddle the gate.
    fn certified_decisions(&self, gates: &ContinuityGates) -> [Option<f64>; 3] {
        let Some(c) = self.certified() else {
            return [None; 3];
        };
        let g0_gate = gates.g0_gap.max(self.recorded_tolerance.unwrap_or(0.0));
        let decide = |upper: f64, lower: f64, gate: f64| {
            if upper <= gate {
                Some(upper)
            } else if lower > gate {
                Some(lower)
            } else {
                None
            }
        };
        [
            decide(c.g0_upper, c.lower[0], g0_gate),
            decide(c.g1_upper, c.lower[1], gates.g1_normal),
            decide(c.g2_upper, c.lower[2], self.g2_gate(gates)),
        ]
    }

    /// Whether the certificate decides every gate for this seam.
    pub fn certificate_decides(&self, gates: &ContinuityGates) -> bool {
        self.certified_decisions(gates).iter().all(Option::is_some)
    }

    /// `(g0, g1, g2)` the classification uses: each certified decision
    /// where the certificate makes one, the sampled maximum otherwise
    /// (the recorded fallback). The gap always keeps the sampled
    /// distance to the edge curve too (the trim contract).
    pub fn classified_residuals(&self, gates: &ContinuityGates) -> (f64, f64, f64) {
        let [g0, g1, g2] = self.certified_decisions(gates);
        (
            self.worst_g0_gap.max(g0.unwrap_or(0.0)),
            g1.unwrap_or(self.worst_g1_normal),
            g2.unwrap_or(self.worst_g2_residual),
        )
    }
}
