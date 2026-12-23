//! EDGE_CURVE `same_sense` derivation for STEP export.

use popkern_core::topology::BRep;

/// EDGE_CURVE same_sense: whether the edge's topological direction
/// — defined by its CANONICAL half-edge, the one every loop writes
/// as the FORWARD ORIENTED_EDGE — agrees with the basis curve's
/// parameterization. STEP consumers compute each use's traversal as
/// curve_direction × same_sense × oriented_edge_sense; deriving the
/// flag from anything other than the canonical half-edge (the old
/// code used the trim ordering t_end ≥ t_start) breaks that product
/// for one side of every edge whose canonical use runs against the
/// curve. OpenCASCADE reprojection-heals the damage on simple faces
/// but not on periodic ones: the flagship seam-rim circles are CCW
/// curves whose canonical use is the CW plate-hole side, and the
/// wrongly-true flag reversed the torus-side traversal by a full
/// period (self-intersecting wire, the FreeCAD sliver).
///
/// Which way the canonical half-edge runs is the kernel's one answer
/// (`BRep::fin_along_curve`), the canonical one being the edge's first,
/// which runs its curve where nothing else tells. An edge without a curve is written as the
/// line between its ends, run its way.
pub(super) fn edge_same_sense(brep: &BRep, edge: popkern_core::topology::EdgeHandle) -> bool {
    let Some((data, curve)) = brep
        .edges
        .get(edge)
        .and_then(|e| Some((e, e.curve.as_ref()?)))
    else {
        return true;
    };
    // same_sense relates the edge direction to the curve's UNDERLYING
    // parameterization; a decreasing trim (t_end < t_start) runs the
    // edge against it.
    let trim_increasing = curve.t_end >= curve.t_start;
    brep.fin_along_curve(data.half_edge)
        .and_then(|along| along.known())
        .map_or(trim_increasing, |along| along == trim_increasing)
}
