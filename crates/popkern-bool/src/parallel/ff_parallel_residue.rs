//! Trim-residue record intake for the parallel pair loop (split from
//! `ff_parallel.rs` under the 500-line structural budget).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::FaceHandle;

use crate::intersect::IntersectionRecord;

/// A residue's end shared with a kept sibling's cut bound goes where
/// the sibling's end was refined (`moved`: each kept piece end before
/// and after its junction refinement), so the two pieces of one source
/// still meet at one point. The residue's own ends are never refined
/// against the boundaries (see `push_residue_records`); this moves an
/// end only to a place its sibling's refinement already proved, and
/// only where the end sat on the sibling's unrefined end. Measured: a
/// ball's NURBS face crossing a dome block's side face grazes the
/// dome's rim three times within 3e-5; the kept pieces' ends were
/// refined 2.85e-5 onto the rim junction while the residue between
/// them kept the clip's crossing, 30 tolerances away, and the vertex
/// table declined the partition (growth past its cap).
pub(super) fn follow_sibling_ends(
    residues: &mut [crate::clip::TrimResidue],
    moved: &[(Point3, Point3)],
    (surf_a, surf_b): (&SurfaceGeometry, &SurfaceGeometry),
    tolerance: &Tolerance,
) {
    for (_, piece, shared) in residues.iter_mut() {
        let (t0, t1) = piece.curve_3d.parameter_range();
        for (end, t, is_shared) in [(false, t0, shared.0), (true, t1, shared.1)] {
            if !is_shared {
                continue;
            }
            let p = piece.curve_3d.point_at(t);
            let sibling = moved
                .iter()
                .filter(|(before, after)| {
                    before.distance_to(&p) <= tolerance.linear()
                        && after.distance_to(before) > tolerance.linear()
                })
                .min_by(|x, y| x.0.distance_to(&p).total_cmp(&y.0.distance_to(&p)));
            if let Some(&(_, after)) = sibling {
                crate::clip_endpoint_refine::set_endpoint_3d_uv(
                    piece, end, after, surf_a, surf_b, tolerance,
                );
            }
        }
    }
}

/// Convert the clip's trim residues into single-face
/// `IntersectionRecord`s — see `IntersectionRecord::residue_owner_a`
/// (PK-465), inserted at `at`, where the pair's records stood before
/// its kept pieces. Residue ends are NOT junction-refined: refining
/// either end re-strands the m6 mouth chamfer (measured, PK-472: 4
/// sides both ways); an end shared with a kept sibling follows the
/// sibling's refinement (`follow_sibling_ends`).
pub(super) fn push_residue_records(
    records: &mut Vec<IntersectionRecord>,
    at: usize,
    residues: Vec<crate::clip::TrimResidue>,
    face_a: FaceHandle,
    face_b: FaceHandle,
    clip_trace: bool,
) {
    let mut out = Vec::with_capacity(residues.len());
    for (owner_is_a, piece, _shared_ends) in residues {
        if clip_trace {
            let (t0, t1) = piece.curve_3d.parameter_range();
            let p0 = piece.curve_3d.point_at(t0);
            let p1 = piece.curve_3d.point_at(t1);
            eprintln!(
                "  [residue] A{face_a:?} x B{face_b:?} owner={} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
                if owner_is_a { "A" } else { "B" },
                p0.x,
                p0.y,
                p0.z,
                p1.x,
                p1.y,
                p1.z
            );
        }
        out.push(IntersectionRecord {
            residue_owner_a: Some(owner_is_a),
            face_a,
            face_b,
            curve: piece,
            is_tangent: false,
            is_coincident: false,
            start_boundary: Default::default(),
            end_boundary: Default::default(),
        });
    }
    records.splice(at..at, out);
}

#[cfg(test)]
#[path = "ff_parallel_residue_tests.rs"]
mod tests;
