//! A trim residue partitions its owner face only when it runs from
//! boundary to boundary of that face (or to a cut a kept sibling
//! shares). Its windows come from the owner's trim crossings, except
//! at the source record's own domain ends: an SSI record is bounded by
//! both faces' padded parameter boxes, so where the other face's box
//! ends inside the owner face the record starts inside it, and the
//! owner's window opens at the domain end with no crossing there. A
//! residue running from such an end stops short of the owner's
//! boundary and dangles in the fragment walk: a plane × plane line
//! cut by the other face's box started 1215 − 741 = 474 into its
//! owner face and the common fold broke its loop walk (scene 557).
//!
//! Such a residue is not emitted: what it would partition is not
//! decided by a record that stops inside the face, and the owner's
//! regions keep the partition the kept windows give them.

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::clip_uv::{UvClipResult, clip_curve_to_crossings};

/// The trim classifier's boundary band, in linear tolerances: within it
/// a point is not told from the trim boundary by the test that produced
/// the owner's windows.
const BOUNDARY_BAND_TOLERANCES: f64 = 10.0;

/// Whether each end of the residue span `(t_enter, t_exit)` of the
/// record `curve_3d` that lies at the record's domain end stands on
/// `face`'s boundary: within the trim classifier's boundary band of it,
/// measured in space. An end strictly inside the domain came from a
/// trim crossing (or a shared cut) and is not re-checked, and a closed
/// record (its domain ends one point within the reach) has no end.
/// Measured: the dangling ends stood 2.3e-3 to 478 from their owner's
/// boundary (scenes 557, 1208); a record cut three tolerances short of
/// its owner's edge (scene 218, 3.0e-6 on a 5e-3 body) still partitions
/// it, and dropping it left two faces crossing.
pub(super) fn residue_ends_on_owner_boundary(
    brep: &BRep,
    face: FaceHandle,
    curve_3d: &NurbsCurve,
    span: (f64, f64),
) -> bool {
    let (t_min, t_max) = curve_3d.parameter_range();
    let eps = (t_max - t_min).abs().max(1e-12) * 1e-9;
    let reach = Tolerance::default().linear_reach();
    if curve_3d
        .point_at(t_min)
        .distance_to(&curve_3d.point_at(t_max))
        <= reach
    {
        return true;
    }
    let band = BOUNDARY_BAND_TOLERANCES * Tolerance::default().linear();
    [(span.0, t_min), (span.1, t_max)]
        .into_iter()
        .filter(|&(end, domain_end)| (end - domain_end).abs() <= eps)
        .all(|(end, _)| brep.point_near_face_boundary(face, &curve_3d.point_at(end), band))
}

/// DROPPED-SIDE RESIDUES (PK-465): a record fully outside ONE face's
/// trim still partitions the OTHER face wherever that side produced
/// real windows — the record's surface keeps crossing it. Measured on
/// the angled tap: the thread tool's ridge-root band runs flush along
/// the drilled bore wall and exits the plate through the mouth
/// opening; its plate-top crossing records clip to A=Outside (they lie
/// inside the mouth ellipse), the band kept walking top-to-bottom as
/// one region, classified whole from a below-plate sample, and the
/// served body carried the band's above-plate flap as a masked ghost
/// weave (55 self-twinned strands). The windowed side's spans are
/// emitted as single-face residues instead of discarding the partition
/// outright, under the joint-window residues' gating (the caller's).
///
/// Scope: only records whose Outside verdict is the IN-HOLE shape —
/// inside the face's OUTER trim but inside an inner loop (the other
/// operand's surface exits through the opening; the mouth of a drilled
/// hole is the measured case). A record truly outside the outer trim
/// partitions nothing real on the other face's material — emitting
/// those as slits wove phantom boundaries through a flush union
/// (measured: the project-box boss union's serve deviated 7.8e-3 with
/// unscoped emission). A span from the record's own domain end that
/// stops inside its owner is not emitted either
/// ([`residue_ends_on_owner_boundary`]).
pub(super) fn dropped_side_residues(
    a: (&BRep, FaceHandle),
    b: (&BRep, FaceHandle),
    curve: &CurveOnSurface,
    clips: (&UvClipResult, &UvClipResult),
    res: &mut Vec<crate::clip::TrimResidue>,
) {
    let outside_is_in_hole = |outside_a: bool| -> bool {
        let (other, uv) = if outside_a {
            (a, &curve.curve_uv1)
        } else {
            (b, &curve.curve_uv2)
        };
        off_span_in_opening(other, uv, uv.parameter_range())
    };
    let (ws, owner_is_a) = match clips {
        (UvClipResult::Windows(wa), UvClipResult::Outside) => (wa, true),
        (UvClipResult::Outside, UvClipResult::Windows(wb)) => (wb, false),
        _ => return,
    };
    if !outside_is_in_hole(!owner_is_a) {
        return;
    }
    let (owner, face) = if owner_is_a { a } else { b };
    let (t_min, t_max) = curve.curve_3d.parameter_range();
    let span_eps = (t_max - t_min).abs().max(1e-12) * 1e-6;
    for &(t_enter, t_exit) in ws {
        if t_exit - t_enter < span_eps
            || t_exit > t_max + 1e-12
            || !residue_ends_on_owner_boundary(owner, face, &curve.curve_3d, (t_enter, t_exit))
        {
            continue;
        }
        let (Some(clipped_3d), Some(clipped_uv1), Some(clipped_uv2)) = (
            clip_curve_to_crossings(&curve.curve_3d, t_enter, t_exit),
            clip_curve_to_crossings(&curve.curve_uv1, t_enter, t_exit),
            clip_curve_to_crossings(&curve.curve_uv2, t_enter, t_exit),
        ) else {
            continue;
        };
        res.push((
            owner_is_a,
            CurveOnSurface {
                curve_3d: clipped_3d,
                curve_uv1: clipped_uv1,
                curve_uv2: clipped_uv2,
                is_closed: false,
                account: curve.account_between(t_enter, t_exit),
            },
            // No kept sibling on the dropped-side path — no shared cut
            // bound to keep consistent.
            (false, false),
        ));
    }
}

/// Whether the span `span` of a record, off `other`'s trim, lies in an
/// opening of `other` (inside its outer trim, in an inner loop): there
/// the other operand's surface keeps crossing the owner face across a
/// hole, and the span partitions the owner (the angled tap's flank
/// across the drilled mouth, PK-465). A span outside the outer trim lies
/// on the other surface's extension past its face, which bounds nothing
/// of the other operand: it partitions nothing real, and emitted as a
/// residue it carved the owner face along a phantom (generated corpus
/// PR-X3 1556: a box face's plane continued past the box edge across a
/// revolved face to that face's rim once the solver window reached it,
/// and the three-body union served a duplicated sheet; PK-1456). Both
/// residue paths read it. `uv` is the record's pcurve on `other`.
pub(super) fn off_span_in_opening(
    (brep, face): (&BRep, FaceHandle),
    uv: &NurbsCurve,
    span: (f64, f64),
) -> bool {
    let q = uv.point_at(0.5 * (span.0 + span.1));
    crate::split_inner_loop::point_inside_face_uv(brep, face, q, &Tolerance::default())
        && !crate::split_inner_loop::point_inside_face_region_uv(
            brep,
            face,
            q,
            &Tolerance::default(),
        )
}

#[cfg(test)]
#[path = "clip_residue_reach_tests.rs"]
mod tests;
