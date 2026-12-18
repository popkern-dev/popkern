//! A clip boundary's chart and its units: which parameters are lengths,
//! for tests and solves that must read each parameter in its own units
//! (docs/architecture/fixed-resolution.md S2).

use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::topology::{BRep, HalfEdgeHandle};

/// Which of the boundary's face's chart parameters are lengths
/// (`SurfaceGeometry::parameters_are_lengths`), read off its first edge's
/// face; neither when the face has no surface.
pub(super) fn chart_lengths(
    brep: &BRep,
    boundary: &[(HalfEdgeHandle, NurbsCurve)],
) -> (bool, bool) {
    boundary_surface(brep, boundary).map_or((false, false), |s| s.parameters_are_lengths())
}

/// The surface of the boundary's face, read off its first edge.
pub(super) fn boundary_surface<'a>(
    brep: &'a BRep,
    boundary: &[(HalfEdgeHandle, NurbsCurve)],
) -> Option<&'a popkern_core::geometry::surface::SurfaceGeometry> {
    let he = brep.half_edges.get(boundary.first()?.0)?;
    let face = brep.faces.get(brep.loops.get(he.loop_)?.face)?;
    face.surface.as_ref().map(|s| &s.geometry)
}
