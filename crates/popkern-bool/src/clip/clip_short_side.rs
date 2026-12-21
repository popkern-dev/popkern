//! An open record crossing a face's boundary once, close to its own end
//! (PK-1401).
//!
//! Each side of a lone crossing is one verdict throughout, read by the
//! face's containment midway along it. A side shorter than the band round
//! the boundary has no verdict there, and no verdict was read as outside:
//! with the long side outside too the record was dropped whole. A curve
//! that crosses one operand's edge and then the other's 9e-5 further on has
//! exactly such a piece between them, belonging to a third pair of faces;
//! without it the two records either side ended at points 9e-5 apart, each
//! on one operand only (a cone and a frustum, CR-X 7734).
//!
//! Here the crossing decides: the record stands on opposite sides of the
//! crossed edge beyond the linear reach of it, so the two sides differ, and
//! one decided outside by the dense banded containment puts the short one
//! inside.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::clip_crossing_side::EdgeSides;
use super::clip_uv::UvCrossing;

/// The window of `curve_uv` inside `face` when its lone crossing `c` leaves
/// one side too short for a verdict and the other is decided outside;
/// `None` otherwise.
pub(super) fn short_side_window(
    brep: &BRep,
    face: FaceHandle,
    curve_uv: &NurbsCurve,
    c: &UvCrossing,
) -> Option<(f64, f64)> {
    let (t0, t1) = curve_uv.parameter_range();
    let band = super::clip_uv_band::UvBand::of(brep, face, curve_uv);
    let verdict = |t: f64| {
        super::clip_uv_banded::banded_inside_by_chords(brep, face, curve_uv.point_at(t), band)
    };
    let before = verdict(0.5 * (t0 + c.t_curve));
    let after = verdict(0.5 * (c.t_curve + t1));
    let window = match (before, after) {
        (None, Some(false)) => (t0, c.t_curve),
        (Some(false), None) => (c.t_curve, t1),
        _ => return None,
    };
    let kernel = Tolerance::default();
    let sides = EdgeSides::at_crossing(brep, face, curve_uv, c, &kernel)?;
    if !sides.crosses(c, (t0, t1))? {
        return None;
    }
    if popkern_core::trace::trace_enabled("clip") {
        eprintln!("    [uvclip-short] {face:?} window {window:?}");
    }
    Some(window)
}
