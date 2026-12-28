//! Which outlines an imprint draws. A tool's corner that just clips an edge
//! of the target draws a nick a few resolutions long: an outline as a whole
//! is kept or left out, never a piece of one, since the rest would not close.

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve::WindowProjection;
use popkern_core::tolerance::Tolerance;

use super::imprint::ImprintCurve;
use crate::sub_tolerance::{SubToleranceFeature, SubToleranceKind, record};

/// Steps along a curve its length is measured by.
const STEPS: usize = 32;

/// `curves` less the outlines shorter all told than `shortest`, each left
/// out one recorded. Curves that end on each other are one outline.
pub(super) fn large_enough(curves: Vec<ImprintCurve>, shortest: f64) -> Vec<ImprintCurve> {
    let lengths: Vec<f64> = curves.iter().map(length).collect();
    if lengths.iter().all(|&l| l >= shortest) {
        return curves;
    }
    let outline = outlines(&curves);
    let mut total = vec![0.0; curves.len()];
    for (&o, l) in outline.iter().zip(&lengths) {
        total[o] += l;
    }
    let mut kept = Vec::new();
    for (k, curve) in curves.into_iter().enumerate() {
        if total[outline[k]] >= shortest {
            kept.push(curve);
        } else if outline[k] == k {
            let on = &curve.curve.curve_3d;
            record(SubToleranceFeature {
                kind: SubToleranceKind::OutlineNotDrawn,
                location: on.point_at(on.parameter_range().0),
                measured_width: total[k],
                tolerance: shortest,
            });
        }
    }
    kept
}

/// The outline each curve is of, by the first curve of it.
fn outlines(curves: &[ImprintCurve]) -> Vec<usize> {
    let reach = Tolerance::default().linear_reach();
    let mut outline: Vec<usize> = (0..curves.len()).collect();
    for (i, x) in curves.iter().enumerate() {
        let (t0, t1) = x.curve.curve_3d.parameter_range();
        let ends = [t0, t1].map(|t| x.curve.curve_3d.point_at(t));
        for (j, y) in curves.iter().enumerate() {
            if outline[i] == outline[j] {
                continue;
            }
            let on = &y.curve.curve_3d;
            let (s0, s1) = on.parameter_range();
            let window = WindowProjection::new(on, s0, s1);
            let gap = x.curve.account.certainty.gap() + y.curve.account.certainty.gap();
            let meets = |p| on.point_at(window.closest(p)).distance_to(p) <= reach + gap;
            if ends.iter().any(meets) {
                let (first, other) = (outline[i].min(outline[j]), outline[i].max(outline[j]));
                for o in &mut outline {
                    if *o == other {
                        *o = first;
                    }
                }
            }
        }
    }
    outline
}

fn length(curve: &ImprintCurve) -> f64 {
    let on = &curve.curve.curve_3d;
    let (t0, t1) = on.parameter_range();
    let at = |k: usize| on.point_at(t0 + (t1 - t0) * k as f64 / STEPS as f64);
    (0..STEPS).map(|k| at(k).distance_to(&at(k + 1))).sum()
}
