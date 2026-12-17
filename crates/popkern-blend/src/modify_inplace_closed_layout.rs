//! The layout of a closed fillet ring that an in-place radius change
//! re-solves (split from `modify_inplace.rs` for the file budget).

use crate::error::BlendError;
use crate::unfillet_closed_helpers::{Side, classify_support_pair};
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, VertexHandle};

/// Topology layout of a closed-fillet annulus, captured by walking
/// the outer + inner loops. All handles refer to the input BRep.
pub(crate) struct ClosedLayout {
    pub(crate) plane_support: FaceHandle,
    pub(crate) cyl_support: FaceHandle,
    pub(crate) cyl_twin_h: HalfEdgeHandle,
    pub(crate) plane_edge: EdgeHandle,
    pub(crate) cyl_edge: EdgeHandle,
    pub(crate) v_plane_side: VertexHandle,
    pub(crate) v_cyl_side: VertexHandle,
}

pub(crate) fn collect_closed_layout(
    brep: &BRep,
    fillet_face: FaceHandle,
) -> Result<ClosedLayout, BlendError> {
    let face_data = brep
        .faces
        .get(fillet_face)
        .ok_or_else(|| BlendError::InvalidParameter {
            parameter: "fillet_face".to_string(),
            value: format!("{fillet_face:?}"),
            reason: "face handle does not exist".to_string(),
        })?;

    if face_data.inner_loops.len() != 1 {
        return Err(BlendError::InvalidParameter {
            parameter: "fillet_face".to_string(),
            value: format!("{fillet_face:?}"),
            reason: "in-place modify requires exactly one inner loop (closed-fillet annulus)"
                .to_string(),
        });
    }

    let outer_loop_h = face_data.outer_loop;
    let inner_loop_h = face_data.inner_loops[0];

    let outer_he_h = brep.loops[outer_loop_h].half_edge;
    let inner_he_h = brep.loops[inner_loop_h].half_edge;

    let outer_he = brep.half_edges[outer_he_h].clone();
    let inner_he = brep.half_edges[inner_he_h].clone();

    let outer_twin_h = outer_he.require_mate()?;
    let inner_twin_h = inner_he.require_mate()?;
    let outer_support = brep.loops[brep.half_edges[outer_twin_h].loop_].face;
    let inner_support = brep.loops[brep.half_edges[inner_twin_h].loop_].face;

    let (
        plane_support,
        cyl_support,
        _plane_twin_h,
        cyl_twin_h,
        plane_edge,
        cyl_edge,
        v_plane_side,
        v_cyl_side,
    ) = match classify_support_pair(brep, outer_support, inner_support) {
        Side::Outer => (
            outer_support,
            inner_support,
            outer_twin_h,
            inner_twin_h,
            outer_he.edge,
            inner_he.edge,
            outer_he.origin,
            inner_he.origin,
        ),
        Side::Inner => (
            inner_support,
            outer_support,
            inner_twin_h,
            outer_twin_h,
            inner_he.edge,
            outer_he.edge,
            inner_he.origin,
            outer_he.origin,
        ),
        Side::Ambiguous => {
            return Err(BlendError::InvalidParameter {
                parameter: "fillet_face.supports".to_string(),
                value: format!("{outer_support:?}, {inner_support:?}"),
                reason: "could not classify supports — in-place modify needs a plane-cylinder pair"
                    .to_string(),
            });
        }
    };

    Ok(ClosedLayout {
        plane_support,
        cyl_support,
        cyl_twin_h,
        plane_edge,
        cyl_edge,
        v_plane_side,
        v_cyl_side,
    })
}
