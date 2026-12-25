//! A clipped end refined onto a junction lying on its source curve is a
//! re-trim of the source, keeping the piece's parameter domain
//! (PK-1182).
//!
//! The endpoint refinement moves a clipped record piece's end onto its
//! exact junction. At a shallow crossing that move runs along the
//! record: dragging the end control point there bent two balls' overlap
//! circle 5.5e-6 off both spheres (a 4.75e-5 move), and re-authoring
//! around a pinned end rings the pin into the next segments by design.
//! A junction on the source is reached by cutting the source itself over
//! the corrected parameter span, onto the piece's own domain (downstream
//! window ranges and node parameters read it), the three curves alike
//! (they share the source's parameter). Cut, never fitted again: a fit
//! through samples rounded the corner a source makes at a tangent crossing
//! 4 um from the end by 29 tolerances, so the two records of it met nowhere
//! and the crossing was lost (PT-V 10111191).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;

use crate::clip::clip_curve_wrapped;
use crate::clip_endpoint_far::project_onto_curve_dense;

/// Whether moving `curve`'s end control point (`end`: its last) onto `r`
/// takes the curve farther than `limit` from itself anywhere.
pub(crate) fn drag_bends(curve: &NurbsCurve, end: bool, r: Point3, limit: f64) -> bool {
    let mut dragged = curve.clone();
    let slot = if end {
        dragged.control_points.last_mut()
    } else {
        dragged.control_points.first_mut()
    };
    if let Some(cp) = slot {
        *cp = r;
    }
    let (t0, t1) = dragged.parameter_range();
    (1..32).any(|k| {
        let q = dragged.point_at(t0 + (t1 - t0) * f64::from(k) / 32.0);
        project_onto_curve_dense(curve, &q)
            .is_none_or(|t| curve.point_at(t).distance_to(&q) > limit)
    })
}

/// `piece` re-made as `source` from the other end's parameter to
/// `t_star` (the junction `r`'s), on the piece's domain; `false` (piece
/// untouched) when the other end or the piece's middle does not lie on
/// that span of the source, or the cut fails.
pub(crate) fn retrim_on_source(
    piece: &mut CurveOnSurface,
    source: &CurveOnSurface,
    (end, t_star, r): (bool, f64, Point3),
    tolerance: &Tolerance,
) -> bool {
    let linear = tolerance.linear();
    let (p0, p1) = piece.curve_3d.parameter_range();
    let on_source = |q: Point3| {
        project_onto_curve_dense(&source.curve_3d, &q)
            .filter(|&t| source.curve_3d.point_at(t).distance_to(&q) <= linear)
    };
    let other = piece.curve_3d.point_at(if end { p0 } else { p1 });
    let (Some(t_other), Some(t_mid)) = (
        on_source(other),
        on_source(piece.curve_3d.point_at(0.5 * (p0 + p1))),
    ) else {
        return false;
    };
    let (s0, mut s1) = if end {
        (t_other, t_star)
    } else {
        (t_star, t_other)
    };
    // The span must hold the piece; a closed source's span may run round
    // its closure (a piece from 0.752 through 0 to 0.748), taken a
    // period on.
    let (a, b) = source.curve_3d.parameter_range();
    let period = b - a;
    if (p1 - p0).abs() < 1e-300 {
        return false;
    }
    if s1 <= s0 {
        let (start, close) = (source.curve_3d.point_at(a), source.curve_3d.point_at(b));
        if !source.is_closed && start.distance_to(&close) > linear {
            return false;
        }
        s1 += period;
    }
    let holds = |t: f64| (s0..=s1).contains(&t);
    if !holds(t_mid) && !holds(t_mid + period) {
        return false;
    }
    // The span of `src` on the piece's domain.
    let cut = |src: &NurbsCurve| -> Option<NurbsCurve> {
        let mut c = clip_curve_wrapped(src, s0, s1)?;
        let (c0, c1) = c.parameter_range();
        for k in &mut c.knots {
            *k = p0 + (p1 - p0) * ((*k - c0) / (c1 - c0));
        }
        Some(c)
    };
    // A chart curve in the copy the piece's lies in: a span past the
    // closure is cut from the source's start, a whole period back.
    let kept = if end { p0 } else { p1 };
    let chart = |src: &NurbsCurve, old: &NurbsCurve| -> Option<NurbsCurve> {
        let mut c = cut(src)?;
        let round = src.point_at(b) - src.point_at(a);
        let off = old.point_at(kept) - c.point_at(kept);
        let squared = round.dot(&round);
        let turns = if squared > 0.0 {
            (off.dot(&round) / squared).round()
        } else {
            0.0
        };
        // A closure's rounding is no period.
        if turns != 0.0 && 2.0 * off.length() > round.length() && squared > linear * linear {
            for q in &mut c.control_points {
                *q = *q + round * turns;
            }
        }
        Some(c)
    };
    let (Some(mut c3), Some(u1), Some(u2)) = (
        cut(&source.curve_3d),
        chart(&source.curve_uv1, &piece.curve_uv1),
        chart(&source.curve_uv2, &piece.curve_uv2),
    ) else {
        return false;
    };
    // The junction is on the source within the tolerance.
    let slot = if end {
        c3.control_points.last_mut()
    } else {
        c3.control_points.first_mut()
    };
    if let Some(p) = slot {
        *p = r;
    }
    (piece.curve_3d, piece.curve_uv1, piece.curve_uv2) = (c3, u1, u2);
    true
}
