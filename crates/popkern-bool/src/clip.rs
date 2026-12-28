//! What a face covers of its chart: its boundary as curves in the chart,
//! the cell it fills, and pieces of a curve taken by parameter. Where a
//! curve is cut to a face is `crate::chains`'.

pub(crate) mod chart_cell;
mod chart_periods;
pub(crate) mod clip_edge_box;
mod clip_uv;

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

pub(crate) use chart_periods::classification_chart_periods;
pub(crate) use clip_uv::clip_curve_wrapped;

/// Stage 2b.58: extract the underlying `CurveOnSurface` (NURBS
/// triple) from an `EdgeTriple` produced by
/// `compute_edge_geometry_unanchored`. Returns `None` if the
/// triple's curves aren't NURBS-backed — shouldn't happen for the
/// marching path the unanchored API uses, but we guard against
/// future analytic-curve paths defensively.
///
/// Bridges the EdgeTriple-shape returned by the new factory with
/// the `CurveOnSurface`-shape that `crate::chains` and the
/// rest of `popkern-bool`'s pipeline still consume.
pub(crate) fn edge_triple_to_curve_on_surface(
    triple: &popkern_core::geometry::edge_triple::EdgeTriple,
) -> Option<CurveOnSurface> {
    use popkern_core::geometry::curve_account::{CurveAccount, CurveMethod};
    use popkern_core::geometry::edge_triple::EdgeTripleProvenance as Provenance;
    use popkern_core::geometry::pcurve::PcurveGeometry;
    let CurveGeometry::Nurbs(curve_3d) = &triple.curve_3d else {
        return None;
    };
    let PcurveGeometry::Nurbs(curve_uv1) = &triple.pcurve_a.geometry else {
        return None;
    };
    let PcurveGeometry::Nurbs(curve_uv2) = &triple.pcurve_b.geometry else {
        return None;
    };
    let is_closed = matches!(
        triple.topology,
        popkern_core::geometry::edge_triple::EdgeTopology::Closed { .. }
    );
    Some(CurveOnSurface {
        curve_3d: curve_3d.clone(),
        curve_uv1: curve_uv1.clone(),
        curve_uv2: curve_uv2.clone(),
        is_closed,
        account: match triple.provenance {
            Provenance::Solved(account) => account,
            Provenance::AnalyticIntersection { .. } => {
                CurveAccount::exact(CurveMethod::Conic, is_closed)
            }
            Provenance::GregoryBoundary { .. }
            | Provenance::SurfaceBoundary { .. }
            | Provenance::DegenerateSeam { .. } => CurveAccount::given(is_closed),
        },
    })
}

/// Collect vertex positions from the outer loop of a face by walking half-edges.
///
/// Returns an empty `Vec` if the face's loop has no valid half-edges.
/// Uses a bounded iteration limit to prevent infinite loops on broken topology.
pub(crate) fn face_vertex_positions(brep: &BRep, face_handle: FaceHandle) -> Vec<Point3> {
    let face = &brep.faces[face_handle];
    let loop_handle = face.outer_loop;
    let loop_data = match brep.loops.get(loop_handle) {
        Some(l) => l,
        None => return Vec::new(),
    };
    let start_he = loop_data.half_edge;
    if !brep.half_edges.contains_key(start_he) {
        return Vec::new();
    }

    let mut positions = Vec::new();
    let mut current = start_he;
    let limit = brep.half_edges.len() + 1;
    for _ in 0..limit {
        let he = &brep.half_edges[current];
        positions.push(brep.vertices[he.origin].position);
        current = he.next;
        if current == start_he {
            break;
        }
    }
    positions
}

/// Extract the UV boundary of a face from its half-edge pcurves.
///
/// Returns a list of `(half_edge_handle, pcurve)` forming the outer loop
/// boundary in UV space. Returns `None` if any half-edge lacks a pcurve.
pub(crate) fn face_uv_boundary(
    brep: &BRep,
    face: FaceHandle,
) -> Option<Vec<(HalfEdgeHandle, popkern_core::geometry::pcurve::Pcurve)>> {
    let face_data = brep.faces.get(face)?;
    let loop_data = brep.loops.get(face_data.outer_loop)?;
    let start = loop_data.half_edge;
    if !brep.half_edges.contains_key(start) {
        return None;
    }
    let mut boundary = Vec::new();
    let mut cursor = start;
    let limit = brep.half_edges.len() + 1;
    for _ in 0..limit {
        let he = brep.half_edges.get(cursor)?;
        let pcurve = he.pcurve.as_ref()?.clone();
        boundary.push((cursor, pcurve));
        cursor = he.next;
        if cursor == start {
            break;
        }
    }
    Some(boundary)
}

/// The UV contours of a face's INNER loops (holes), one walked
/// contour per loop, in the same `(half_edge, pcurve)` form as
/// [`face_uv_boundary`]. A loop whose half-edge chain is broken or
/// lacks a pcurve is skipped rather than failing the face — the
/// outer boundary alone is still a usable (if hole-blind) answer,
/// and the callers that need holes treat these contours additively.
/// Region-semantics consumers (containment parity, record-crossing
/// detection, boundary-clearance hugging) must see holes: a face
/// that gained an inner loop in an earlier boolean otherwise
/// classifies its hole as face interior, and the next boolean
/// imprints trims INSIDE the hole (measured: a lid∪lip union's ring
/// face at the flush plane — the following vent subtract carved its
/// slot into the ring's hole region, OCC `InvalidImbricationOfWires`,
/// 8 open mesh edges).
pub(crate) fn face_uv_inner_boundaries(
    brep: &BRep,
    face: FaceHandle,
) -> Vec<Vec<(HalfEdgeHandle, popkern_core::geometry::pcurve::Pcurve)>> {
    face_uv_inner_boundary_refs(brep, face)
        .into_iter()
        .map(|c| c.into_iter().map(|(he, pc)| (he, pc.clone())).collect())
        .collect()
}

/// [`face_uv_inner_boundaries`] borrowing the pcurves: the containment
/// tests read them once per query, and cloning every hole's pcurves
/// per query was 6% of a cut into a 63-slot disc (PK-802).
pub(crate) fn face_uv_inner_boundary_refs(
    brep: &BRep,
    face: FaceHandle,
) -> Vec<Vec<(HalfEdgeHandle, &popkern_core::geometry::pcurve::Pcurve)>> {
    face_uv_inner_boundary_refs_except(brep, face, |_| false)
}

/// [`face_uv_inner_boundary_refs`] without the holes `skip` names.
pub(crate) fn face_uv_inner_boundary_refs_except(
    brep: &BRep,
    face: FaceHandle,
    skip: impl Fn(popkern_core::topology::LoopHandle) -> bool,
) -> Vec<Vec<(HalfEdgeHandle, &popkern_core::geometry::pcurve::Pcurve)>> {
    let Some(face_data) = brep.faces.get(face) else {
        return Vec::new();
    };
    let mut contours = Vec::new();
    'loops: for &inner in face_data.inner_loops.iter().filter(|&&lh| !skip(lh)) {
        let Some(loop_data) = brep.loops.get(inner) else {
            continue;
        };
        let start = loop_data.half_edge;
        if !brep.half_edges.contains_key(start) {
            continue;
        }
        let mut contour = Vec::new();
        let mut cursor = start;
        let limit = brep.half_edges.len() + 1;
        for _ in 0..limit {
            let Some(he) = brep.half_edges.get(cursor) else {
                continue 'loops;
            };
            let Some(pcurve) = he.pcurve.as_ref() else {
                continue 'loops;
            };
            contour.push((cursor, pcurve));
            cursor = he.next;
            if cursor == start {
                break;
            }
        }
        contours.push(contour);
    }
    contours
}

/// [`face_uv_boundary`] with period branches CHAIN-NORMALIZED: a
/// SEAM edge carries one pcurve shared by both of its uses, so one
/// traversal sits a full period from the walk and the raw contour
/// jumps branches (even-odd containment then reads every interior
/// point as OUTSIDE — a perpendicular bore's essential intersection
/// circle was clipped away against its own cylinder wall and the
/// boolean degraded to the no-records containment path). Each pcurve
/// is shifted by whole periods so its start meets the previous end —
/// the same per-use normalization STEP export performs. Scoped to
/// CONTAINMENT tests; the crossing machinery has its own tuned
/// branch handling and double-shifts if fed normalized input.
#[allow(dead_code)] // prior art kept for the chart-cell campaign
pub(crate) fn face_uv_boundary_chained(
    brep: &BRep,
    face: FaceHandle,
) -> Option<Vec<(HalfEdgeHandle, popkern_core::geometry::pcurve::Pcurve)>> {
    let mut boundary = face_uv_boundary(brep, face)?;
    if let Some((pu, pv)) = brep
        .faces
        .get(face)
        .and_then(|f| f.surface.as_ref())
        .map(|s| classification_chart_periods(&s.geometry))
        && (pu.is_some() || pv.is_some())
        && boundary.len() > 1
    {
        let mut prev_end: Option<popkern_core::geometry::Point3> = None;
        for (_, pc) in boundary.iter_mut() {
            let (t0, t1) = pc.parameter_range();
            let start_pt = pc.point_at(t0);
            if let Some(prev) = prev_end {
                let mut du = 0.0;
                if let Some(p) = pu {
                    du = ((prev.x - start_pt.x) / p).round() * p;
                }
                let mut dv = 0.0;
                if let Some(p) = pv {
                    dv = ((prev.y - start_pt.y) / p).round() * p;
                }
                if du != 0.0 || dv != 0.0 {
                    *pc = pc.translated_uv(du, dv);
                }
            }
            prev_end = Some(pc.point_at(t1));
        }
    }
    Some(boundary)
}

/// True when EVERY boundary half-edge of `face` has its twin in one
/// of the face's own loops — the face's boundary is nothing but its
/// own seams (a revolved circle's torus: tube seam and equator seam),
/// so it has no genuine boundary and covers its whole chart. Every
/// on-surface point is on such a face.
pub(crate) fn face_covers_full_chart(brep: &BRep, face: FaceHandle) -> bool {
    let Some(boundary) = face_uv_boundary(brep, face) else {
        return false;
    };
    // Twice-used SEAMS cover the chart; a sheet's free edges are used
    // twice too (its mirror loop) and bound it (PK-978).
    !boundary.is_empty()
        && boundary.iter().all(|(he, _)| {
            brep.half_edges
                .get(*he)
                .is_some_and(|h| !brep.is_mirrored_boundary_edge(h.edge))
                && brep
                    .half_edges
                    .get(*he)
                    .and_then(|h| h.mate().and_then(|m| brep.half_edges.get(m)))
                    .and_then(|t| brep.loops.get(t.loop_))
                    .is_some_and(|l| l.face == face)
        })
}

/// PK-304 classification gate: is a torus-surface hit at `(u, v)` on
/// `face`'s chart cell? `Some(true/false)` = decisive; `None` = the
/// hit sits within a border sliver of the cell (ambiguous — belongs
/// to the neighbouring patch as much as this one) or the face is not
/// cell-resolvable, and the caller should treat the ray as poisoned.
pub(crate) fn torus_hit_in_face_cell(
    brep: &BRep,
    face: FaceHandle,
    u: f64,
    v: f64,
    tolerance: &popkern_core::tolerance::Tolerance,
) -> Option<bool> {
    let Some(cell) = chart_cell::face_chart_cell(brep, face, tolerance) else {
        // A face with no genuine boundary (both seams of a revolved
        // circle's torus, nothing else) covers its whole chart: every
        // surface hit is on it. Answering "unknown" poisoned every ray
        // from inside the tube and a box subtraction dropped the cut
        // plane's annulus as Outside (PK-418).
        return face_covers_full_chart(brep, face).then_some(true);
    };
    let (fu, fv) = cell.fold(u, v);
    let border = 1.0e-7;
    let near_border = (fu - cell.u_range.0).abs() < border
        || (fu - cell.u_range.1).abs() < border
        || (fv - cell.v_range.0).abs() < border
        || (fv - cell.v_range.1).abs() < border;
    if near_border {
        return None;
    }
    Some(cell.contains(u, v))
}

#[cfg(test)]
#[path = "clip_tests.rs"]
mod tests;
