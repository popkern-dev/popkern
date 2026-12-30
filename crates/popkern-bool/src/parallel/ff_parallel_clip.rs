//! The curves of one face pair cut to its two faces and made records.

use popkern_core::answer::Answer;
use popkern_core::geometry::CurveEval;
use popkern_core::geometry::close_call::nearer_parallel_than;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::intersection::{
    SurfaceSurfaceIntersection, SurfaceSurfaceIntersectionResult,
};
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::ff_parallel_trace::{TraceFlags, trace_clip_input, trace_clip_output};
use super::{FacePairTask, PairInputs};
use crate::chains::{ChainDeclined, PairCutter};
use crate::intersect::IntersectionRecord;

/// Cuts one pair's curves to the two faces.
pub(super) fn clip_and_classify(
    task: &FacePairTask,
    inp: &PairInputs<'_>,
    result: &SurfaceSurfaceIntersectionResult,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    trace: TraceFlags,
) -> Result<Vec<IntersectionRecord>, ChainDeclined> {
    let FacePairTask { face_a, face_b, .. } = *task;
    let cutter = PairCutter::new((a, face_a), (b, face_b), tolerance);
    // A curve clear of either face is on neither: it is not cut.
    let pad = super::ff_parallel_reach::REACH_TOLERANCES * tolerance.linear();
    let clear = |curve: &CurveOnSurface| {
        [(inp.surf_a, &task.boxes[0]), (inp.surf_b, &task.boxes[1])]
            .into_iter()
            .any(|(s, b)| super::ff_parallel_reach::curve_clear_of_face(&curve.curve_3d, s, b, pad))
    };
    // Faces that lie on each other are the coincidence engine's.
    let curves = result.intersections.iter().filter_map(|met| match met {
        SurfaceSurfaceIntersection::Curve(curve) => Some(&**curve),
        SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
    });
    let curves: Vec<&CurveOnSurface> = curves.filter(|c| !clear(c)).collect();
    let mut records = Vec::new();
    for (curve, cut) in curves.iter().zip(cutter.cut(&curves)?) {
        if trace.clip {
            let faces = (face_a, face_b);
            trace_clip_input(
                faces.0,
                faces.1,
                inp.surf_a,
                inp.surf_b,
                curve,
                cut.kept.len(),
            );
            for piece in &cut.kept {
                trace_clip_output(face_a, face_b, piece);
            }
        }
        let record = |curve, is_tangent| IntersectionRecord {
            face_a,
            face_b,
            curve,
            is_tangent,
            is_coincident: false,
        };
        records.extend(cut.kept.into_iter().map(|piece| {
            let tangent = tangent_at_its_middle(&piece, inp, tolerance);
            record(piece, tangent)
        }));
    }
    Ok(records)
}

/// Whether the two surfaces are tangent at the middle of `piece`.
fn tangent_at_its_middle(
    piece: &CurveOnSurface,
    inp: &PairInputs<'_>,
    tolerance: &Tolerance,
) -> bool {
    let (t0, t1) = piece.curve_3d.parameter_range();
    let middle = 0.5 * (t0 + t1);
    let (uv1, uv2) = (
        piece.curve_uv1.point_at(middle),
        piece.curve_uv2.point_at(middle),
    );
    let n1 = inp.surf_a.normal_at(uv1.x, uv1.y);
    let n2 = inp.surf_b.normal_at(uv2.x, uv2.y);
    nearer_parallel_than(&n1, &n2, tolerance.angular()) == Answer::Known(true)
}
