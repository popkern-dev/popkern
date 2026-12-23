//! Whether a record with no outer-boundary crossing crosses one of the
//! face's holes (PK-1024).
//!
//! The crossing finder is deliberately outer-loop-only: the split
//! stage's hole machinery partitions records that run through holes,
//! and expects them at full span. A record crossing no outer edge then
//! reaches the zero-crossing containment vote, which samples five
//! stations and keeps the record on a majority inside the face region.
//! That vote is for records wholly on one side; a record crossing a
//! hole is not, and when most of it lies in the hole (a pin's cap
//! circle 2.7e-3 into a window wall: an arc of 0.19 inside the face,
//! 10 around) every station lands in the hole and the record dropped,
//! stranding the lens (graph-merge and the complex both found it half
//! registered). Crossing a hole's rim is an exact curve intersection,
//! not a sampling question.

use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::intersection::intersect_curves;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// Whether `curve_uv` crosses (or touches) an inner loop of `face` in
/// its chart, each rim met at every period copy the record reaches: the
/// two are lifted apart freely on a closed surface, and a ball's circle
/// lifted one turn from the rim of the ball it was joined to met nothing,
/// went to the vote, and was dropped though a third of it lay on the face
/// (generated corpus SS-X3 12322, PK-1401).
pub(super) fn crosses_inner_loop(
    brep: &BRep,
    face: FaceHandle,
    curve_uv: &NurbsCurve,
    tolerance: &Tolerance,
) -> bool {
    use popkern_core::geometry::curve::CurveEval;
    let surface = brep
        .faces
        .get(face)
        .and_then(|f| f.surface.as_ref())
        .map(|s| &s.geometry);
    let periods = surface.map_or(
        (None, None),
        super::chart_periods::classification_chart_periods,
    );
    let copies = period_copies(curve_uv, periods);
    let curve_range = curve_uv.parameter_range();
    let pad = super::clip_rim_reach::RIM_REACH_TOLERANCES * tolerance.linear();
    crate::clip::face_uv_inner_boundary_refs(brep, face)
        .iter()
        .flatten()
        .any(|(_, pc)| {
            let (a, b) = pc.parameter_range();
            if !(a.is_finite() && b.is_finite()) {
                return false;
            }
            // A rim the record cannot reach is not converted (PK-1168).
            let reached: Vec<&NurbsCurve> = copies
                .iter()
                .filter(|q| !super::clip_rim_reach::rim_clear_of_query(pc, q, pad))
                .collect();
            if reached.is_empty() {
                return false;
            }
            let rim = match surface {
                Some(s) => pc.to_nurbs_on_surface(s, 1e-3 * tolerance.linear()).0,
                None => pc.to_nurbs(),
            };
            let rim_range = rim.parameter_range();
            let rim = CurveGeometry::Nurbs(rim);
            reached.into_iter().any(|q| {
                let query = CurveGeometry::Nurbs(q.clone());
                let chart_tolerance = surface.map_or(*tolerance, |s| tolerance.in_chart_units(s));
                intersect_curves(&rim, rim_range, &query, curve_range, &chart_tolerance)
                    .map_or(true, |r| !r.intersections.is_empty())
            })
        })
}

/// `curve_uv` and its copies up to two whole periods away either way (a
/// rim and a record are each lifted within a period of the chart's own).
fn period_copies(curve_uv: &NurbsCurve, (pu, pv): (Option<f64>, Option<f64>)) -> Vec<NurbsCurve> {
    let shifts = |p: Option<f64>| match p {
        Some(p) => (-2..=2).map(|k| f64::from(k) * p).collect(),
        None => vec![0.0],
    };
    let dv = shifts(pv);
    shifts(pu)
        .into_iter()
        .flat_map(|u| dv.iter().map(move |&v| (u, v)))
        .map(|(u, v)| {
            let mut copy = curve_uv.clone();
            for p in &mut copy.control_points {
                p.x += u;
                p.y += v;
            }
            copy
        })
        .collect()
}

#[cfg(test)]
#[path = "clip_inner_crossing_tests.rs"]
mod tests;
