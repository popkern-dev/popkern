//! An open record's crossing hull extended over an end span that runs
//! inside the face.
//!
//! The hull `[t_enter, t_exit]` of an open record's boundary crossings
//! is kept on the premise that the record enters the face at the first
//! crossing and leaves at the last, so its ends beyond them lie outside.
//! A crossing where the record only grazes the boundary (runs along an
//! edge within the tolerance and turns back in) breaks that premise:
//! the span before it is face interior. A cone's record on a
//! cylinder's cap grazed the cap's rim for 4e-5 and the 7.7e-5 before
//! the graze was dropped; the record split there continued inside the face from
//! the same point, so the shared node dangled and the three-body
//! partition declined with the record half registered (scene 986).
//!
//! An end span joins the hull only on positive evidence: of its samples
//! read off the boundary band (the gap read to the boundary's chords,
//! `banded_inside_by_chords`), none outside and at least one inside. A
//! span riding the boundary abstains throughout and keeps
//! the hull, as does a padded trace running out past the face.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::topology::{BRep, FaceHandle};

/// Samples read along an end span (its interior eighths).
const END_SPAN_SAMPLES: usize = 7;

/// The hull `(t_enter, t_exit)` of an open record on `face`, run out to
/// the record's end over each end span read inside the face.
pub(super) fn extend_over_inside_ends(
    brep: &BRep,
    face: FaceHandle,
    curve_uv: &NurbsCurve,
    (t_enter, t_exit): (f64, f64),
) -> (f64, f64) {
    let (t_min, t_max) = curve_uv.parameter_range();
    let span = (t_max - t_min).abs().max(1e-12);
    let band = super::clip_uv_band::UvBand::of(brep, face, curve_uv);
    let reads_inside = |a: f64, b: f64| -> bool {
        if b - a <= span * 1e-6 {
            return false;
        }
        let mut inside = 0usize;
        for k in 1..=END_SPAN_SAMPLES {
            let t = a + (b - a) * k as f64 / (END_SPAN_SAMPLES + 1) as f64;
            match super::clip_uv_banded::banded_inside_by_chords(
                brep,
                face,
                curve_uv.point_at(t),
                band,
            ) {
                Some(true) => inside += 1,
                Some(false) => return false,
                None => {}
            }
        }
        inside > 0
    };
    let lo = if reads_inside(t_min, t_enter) {
        t_min
    } else {
        t_enter
    };
    let hi = if reads_inside(t_exit, t_max) {
        t_max
    } else {
        t_exit
    };
    (lo, hi)
}

#[cfg(test)]
#[path = "clip_hull_ends_tests.rs"]
mod tests;
