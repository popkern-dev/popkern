//! Honest per-face UV trim windows for the self-intersection pair
//! machinery (PK-328 root fix).
//!
//! The pair scan derived its windows from OUTER-LOOP VERTEX POSITIONS
//! (`exact_bounded_parameter_range`). A closed analytic face carries
//! its loop vertices only at seam anchors — a bore-skin cylinder's
//! outer loop is two seam-anchored circles, so every vertex projects
//! to ONE angle and the u-window collapses to a point. The degenerate-
//! range guard then skipped the pair silently, and a hollow whose
//! void skins genuinely crossed (bore skin r = 0.356 through the side
//! skin at y = 0.156, 0.012 deep) passed `validate_all` clean — the
//! wrong-shape-served-clean class the validator exists to catch.
//! Special arms (cylinder×cylinder, coaxial torus) masked the class
//! for their pairs; the generic arm had it for every closed face.
//!
//! The honest window is the PCURVE-sampled trim window: pcurves are
//! chart-coherent per loop, so a wrapped loop's samples span the full
//! period. Faces without pcurves fall back to the positional window.

use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::uv_projection;
use crate::topology::{BRep, FaceHandle};

use super::self_intersection_trim::{
    OutlineRefine as Refine, UvPointForSense as UvPoint, chart_periods,
};

/// A box in a face's chart: its extent along u and along v.
type UvWindow = ((f64, f64), (f64, f64));

/// Samples per pcurve span when accumulating the window.
const PCURVE_SAMPLES: usize = 8;

/// The face's trim window in UV: the bounding box of its loops'
/// pcurve samples (all loops), falling back to the vertex-positional
/// window when no pcurve contributed.
pub(crate) fn face_trim_uv_window(
    brep: &BRep,
    fh: FaceHandle,
    surface: &SurfaceGeometry,
) -> ((f64, f64), (f64, f64)) {
    face_pcurve_uv_window(brep, fh).unwrap_or_else(|| {
        let positions = brep.face_outer_loop_positions(fh);
        uv_projection::exact_bounded_parameter_range(&positions, surface)
    })
}

/// The bounding box of the face's loops' pcurve samples (all loops),
/// in the chart its trim is classified in; `None` when no loop carries
/// a pcurve.
pub(crate) fn face_pcurve_uv_window(
    brep: &BRep,
    fh: FaceHandle,
) -> Option<((f64, f64), (f64, f64))> {
    let mut lo = (f64::MAX, f64::MAX);
    let mut hi = (f64::MIN, f64::MIN);
    let mut any = false;
    if let Some(face) = brep.faces.get(fh) {
        let loops = std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied());
        for lh in loops {
            let Some(loop_data) = brep.loops.get(lh) else {
                continue;
            };
            let start = loop_data.half_edge;
            if !brep.half_edges.contains_key(start) {
                continue;
            }
            let mut cursor = start;
            let bound = brep.half_edges.len();
            let mut steps = 0usize;
            while let Some(he) = brep.half_edges.get(cursor) {
                if let Some(pcurve) = he.pcurve.as_ref() {
                    let (t0, t1) = pcurve.parameter_range();
                    for k in 0..=PCURVE_SAMPLES {
                        let t = t0 + (t1 - t0) * k as f64 / PCURVE_SAMPLES as f64;
                        let q = pcurve.point_at(t);
                        lo = (lo.0.min(q.x), lo.1.min(q.y));
                        hi = (hi.0.max(q.x), hi.1.max(q.y));
                        any = true;
                    }
                }
                cursor = he.next;
                steps += 1;
                if cursor == start || steps > bound {
                    break;
                }
            }
        }
    }
    let raw = any.then_some(((lo.0, hi.0), (lo.1, hi.1)))?;
    Some(joined_window(brep, fh, raw).unwrap_or(raw))
}

/// `raw`, the box of the face's pcurves each on the branch it was written on,
/// widened where the outer loop, joined into one run, goes farther round a
/// closed chart. A ball's piece whose loop runs a whole turn through a pole,
/// its trims on three branches, had a box of 235 degrees: a third of it was
/// never looked at, and the winding about the body came out no whole number
/// (corpus SL-V 17043).
fn joined_window(brep: &BRep, fh: FaceHandle, raw: UvWindow) -> Option<UvWindow> {
    let face = brep.faces.get(fh)?;
    let surface = &face.surface.as_ref()?.geometry;
    let (period_u, period_v) = chart_periods(surface);
    let short = |(lo, hi): (f64, f64), period: Option<f64>| period.is_some_and(|p| hi - lo < p);
    if !short(raw.0, period_u) && !short(raw.1, period_v) {
        return None;
    }
    // Its samples as they are: no chord is refined about any point.
    let (query, refine) = (
        UvPoint {
            u: raw.0.0,
            v: raw.1.0,
        },
        Refine {
            band: f64::INFINITY,
            reach: 0.0,
        },
    );
    let ring = brep.loop_uv_polygon_refined(face.outer_loop, surface, query, refine)?;
    let run = |of: fn(&UvPoint) -> f64| {
        let ends = (f64::INFINITY, f64::NEG_INFINITY);
        let at = ring.iter().map(of);
        at.fold(ends, |(lo, hi), x| (lo.min(x), hi.max(x)))
    };
    let widest = |own: (f64, f64), joined: (f64, f64), period: Option<f64>| match period {
        Some(p) if short(own, period) && joined.1 - joined.0 > own.1 - own.0 => {
            (joined.0, joined.1.min(joined.0 + p))
        }
        _ => own,
    };
    Some((
        widest(raw.0, run(|q| q.u), period_u),
        widest(raw.1, run(|q| q.v), period_v),
    ))
}
