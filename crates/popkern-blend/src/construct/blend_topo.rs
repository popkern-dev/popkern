//! Topology walking helpers for vertex blend insertion.
//!
//! Provides functions to walk around a vertex in the BRep topology,
//! collect adjacent faces, anchor vertices, and incident edges.
//! These are used by [`super::blend_insert`] during blend face insertion.

use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, VertexHandle};

use crate::construct::EdgeGeometry;
use crate::fillet_surface::FilletSurfaceResult;

/// Repair a vertex's outgoing half-edge if it has become stale.
///
/// After edge splitting and face splitting, a vertex's `outgoing` field
/// may point to a half-edge that was removed. This scans all half-edges
/// to find one originating from the vertex and updates the field.
pub(crate) fn repair_vertex_outgoing(brep: &mut BRep, vertex: VertexHandle) -> Result<(), String> {
    let v = brep
        .vertices
        .get(vertex)
        .ok_or_else(|| format!("vertex {vertex:?} not found"))?;

    if brep.half_edges.contains_key(v.outgoing) {
        return Ok(()); // Already valid.
    }

    // Scan for any half-edge originating from this vertex.
    let mut found = None;
    for (he_handle, he) in &brep.half_edges {
        if he.origin == vertex {
            found = Some(he_handle);
            break;
        }
    }

    let new_outgoing = found.ok_or_else(|| {
        let count = brep
            .half_edges
            .values()
            .filter(|he| he.origin == vertex)
            .count();
        format!("vertex {vertex:?} has no half-edges originating from it (scan found {count})")
    })?;
    brep.set_vertex_outgoing(vertex, new_outgoing);
    Ok(())
}

/// Collect faces around a vertex with the half-edge arriving at V.
///
/// Returns `(face, he_arriving_at_v)` for each face incident to V.
pub(crate) fn collect_faces_around_vertex(
    brep: &BRep,
    vertex: VertexHandle,
) -> Result<Vec<(FaceHandle, HalfEdgeHandle)>, String> {
    let outgoing = brep
        .vertices
        .get(vertex)
        .ok_or_else(|| format!("vertex {vertex:?} not found"))?
        .outgoing;

    if !brep.half_edges.contains_key(outgoing) {
        return Err(format!("vertex {vertex:?} has no valid outgoing half-edge"));
    }

    let mut faces = Vec::new();
    let mut seen_faces = HashSet::default();
    let mut cursor = outgoing;
    let max_iters = brep.half_edges.len() + 1;
    let mut iters = 0;

    loop {
        let he = brep
            .half_edges
            .get(cursor)
            .ok_or_else(|| format!("half-edge {cursor:?} not found"))?;

        let face = brep.loops[he.loop_].face;
        if seen_faces.insert(face) {
            faces.push((face, he.prev));
        }

        cursor = brep.half_edges[he.require_mate().map_err(|e| e.to_string())?].next;
        iters += 1;
        if cursor == outgoing || iters >= max_iters {
            break;
        }
    }

    Ok(faces)
}

/// Compute the V-side trim-endpoint positions that lie on `face`'s
/// supporting plane. Each incident fillet contributes exactly one
/// such point (its trim curve that's co-planar with `face`, closest
/// point to V). For a trihedral corner's planar adjacent face this
/// yields 2 target positions — the 2 fillets bounding that face.
///
/// **Why not distance-based matching?** A vertex on a cube edge
/// at distance `r` from V matches *some* fillet's radius but is
/// not necessarily a trim endpoint of any fillet incident to the
/// current face. Example: on the mixed-radius cube's `y=0` corner
/// region, `V14 = (0.10, 0, 0)` sits at distance 0.10 (matching
/// fillet-1's radius) but fillet-1 bounds `z=0` and `x=0`, not
/// `y=0`. Distance-based matching picked V14 as a y=0 anchor and
/// cut the wrong chord. The plane-containment test filters on the
/// actual face the trim lies on.
/// Find the per-face fillet-trim-endpoint anchors for a face
/// incident to `vertex`. For every fillet whose trim curves lie on
/// `face`'s plane (identified by [`collect_radii_for_face`]), picks
/// the face-loop vertex at distance `r` from V. Matching by
/// (plane-filtered radius, face-loop membership) together is what
/// makes this robust: a vertex at distance `r` from V that's *on*
/// `face` but NOT actually the trim endpoint of a fillet on
/// `face` (e.g. a cube-sub perp-split from a different fillet's
/// radius match) is excluded because the matching radius only
/// lists fillets bordering `face`.
///
/// For a trihedral corner's planar adjacent face the return is
/// exactly two vertices — the two trim endpoints of the two
/// fillets that bound this face.
pub(crate) fn find_face_trim_anchors(
    brep: &BRep,
    face: FaceHandle,
    vertex: VertexHandle,
    edge_geometries: &[EdgeGeometry],
    tolerance: &Tolerance,
) -> Result<Vec<VertexHandle>, String> {
    let radii = super::blend_topo_curved::collect_radii_for_face(
        brep,
        face,
        vertex,
        edge_geometries,
        tolerance,
    );
    if crate::direct_apex_trace::enabled() {
        eprintln!(
            "[direct-apex-trace] find_face_trim_anchors face={face:?} vertex={vertex:?} radii={radii:?}"
        );
    }
    if radii.is_empty() {
        return Ok(Vec::new());
    }

    brep.faces
        .get(face)
        .ok_or_else(|| format!("face {face:?} not found"))?;
    let v_pos = brep
        .vertices
        .get(vertex)
        .ok_or_else(|| format!("vertex {vertex:?} not found"))?
        .position;

    // Match band: absolute BRep tolerance + 0.1%-of-radius
    // padding. Tight enough to exclude chord-crossing points at
    // `√(r_a² + r_b²) ≥ r·√2` — the gap between a true perp-split
    // vertex at `r` and the nearest crossing point is O(r),
    // orders of magnitude larger than this band.
    let min_r = radii
        .iter()
        .copied()
        .filter(|r| r.is_finite() && *r > 0.0)
        .fold(f64::INFINITY, f64::min);
    // The band must stay under the r(sqrt2 - 1) = 0.41 r gap at any
    // tolerance: 100 tolerances alone crossed it below r/tol = 241, the
    // crossing points matched as anchors and the corner carved through
    // the ball's feet (a 1.6 mm cube at tolerance 1e-6 served 2% short,
    // self-intersecting; PK-860).
    let band = (tolerance.linear() * 100.0)
        .min(min_r * 0.2)
        .max(min_r * 1e-3);

    // All loops, not just the outer one: hole-loop anchors are the
    // norm on pierced curved supports (PK-141).
    let loop_hes = super::blend_topo_curved::face_all_loop_half_edges(brep, face);
    let mut anchors: Vec<VertexHandle> = Vec::new();
    for &he in &loop_hes {
        let vh = brep.half_edges[he].origin;
        if vh != vertex {
            let vpos = brep.vertices[vh].position;
            let d = v_pos.distance_to(&vpos);
            if radii.iter().any(|&r| (d - r).abs() < band) && !anchors.contains(&vh) {
                anchors.push(vh);
            }
        }
    }

    // Tier 2 — band-incidence identity. The radius band above assumes
    // a trim end sits at exactly distance r from the apex; true on
    // prismatic corners, FALSE on pyramid apices whose dihedral puts
    // ends at ~1.18r and on boundary-conditioned marches that move
    // ends by ~5e-4 (measured: pyramid5_mixed found 0 anchors and the
    // whole smooth blend fell to Mitred). The construction-honest
    // anchor is a loop vertex of THIS face that is also incident to a
    // fillet BAND face (a cylinder whose radius matches one of this
    // corner's fillet radii), within the corner's reach of the apex.
    if anchors.len() < 2 {
        let max_r = radii
            .iter()
            .copied()
            .filter(|r| r.is_finite() && *r > 0.0)
            .fold(0.0, f64::max);
        let trace = crate::direct_apex_trace::enabled();
        let touches_band = |vh: VertexHandle| -> bool {
            let Some(v) = brep.vertices.get(vh) else {
                return false;
            };
            let mut cursor = v.outgoing;
            if !brep.half_edges.contains_key(cursor) {
                if trace {
                    eprintln!("[direct-apex-trace]     t2 {vh:?}: STALE outgoing {cursor:?}");
                }
                return false;
            }
            let fan_start = cursor;
            let mut star: Vec<String> = Vec::new();
            for _ in 0..brep.half_edges.len() + 1 {
                let Some(he) = brep.half_edges.get(cursor) else {
                    star.push("BROKEN-he".into());
                    break;
                };
                if let Some(loop_) = brep.loops.get(he.loop_)
                    && let Some(f) = brep.faces.get(loop_.face)
                {
                    if trace {
                        star.push(format!(
                            "{:?}:{}",
                            loop_.face,
                            f.surface
                                .as_ref()
                                .map(|s| {
                                    match &s.geometry {
                                    popkern_core::geometry::surface::SurfaceGeometry::Cylinder {
                                        radius,
                                        ..
                                    } => format!("Cyl(r={radius:.4})"),
                                    g => format!("{:?}", std::mem::discriminant(g)),
                                }
                                })
                                .unwrap_or_else(|| "None".into())
                        ));
                    }
                    if let Some(sof) = f.surface.as_ref()
                        && let popkern_core::geometry::surface::SurfaceGeometry::Cylinder {
                            radius,
                            ..
                        } = sof.geometry
                        && radii
                            .iter()
                            .any(|&r| (radius - r).abs() <= r.max(1e-12) * 1e-3)
                    {
                        if trace {
                            eprintln!(
                                "[direct-apex-trace]     t2 {vh:?}: band HIT, star so far {star:?}"
                            );
                        }
                        return true;
                    }
                }
                let Some(twin) = he.mate().and_then(|m| brep.half_edges.get(m)) else {
                    star.push("BROKEN-twin".into());
                    break;
                };
                cursor = twin.next;
                if cursor == fan_start {
                    break;
                }
            }
            if trace {
                eprintln!("[direct-apex-trace]     t2 {vh:?}: no band, star {star:?}");
            }
            false
        };
        anchors.clear();
        for &he in &loop_hes {
            let vh = brep.half_edges[he].origin;
            if vh != vertex {
                let vpos = brep.vertices[vh].position;
                if v_pos.distance_to(&vpos) <= max_r * 2.0
                    && touches_band(vh)
                    && !anchors.contains(&vh)
                {
                    anchors.push(vh);
                }
            }
        }
        if crate::direct_apex_trace::enabled() {
            eprintln!(
                "[direct-apex-trace]   tier2 band-incidence anchors: {anchors:?} (max_r={max_r:.4})"
            );
        }
    }

    // Tier 3 — curved-support trim-endpoint identity: match loop
    // vertices to the computed trim-curve ENDPOINTS instead of an
    // exact radius distance (tangent-offset anchors on curved
    // supports land ~3% of r off the chord distance, and tier 2's
    // band faces are NURBS strips there, not cylinders).
    if anchors.len() < 2 {
        let tier3 = super::blend_topo_curved::trim_endpoint_anchors(
            brep,
            face,
            vertex,
            edge_geometries,
            &radii,
        );
        if crate::direct_apex_trace::enabled() {
            eprintln!("[direct-apex-trace]   tier3 trim-endpoint anchors: {tier3:?}");
        }
        for vh in tier3 {
            if !anchors.contains(&vh) {
                anchors.push(vh);
            }
        }
    }

    Ok(anchors)
}

/// Find a half-edge originating from the given vertex in a face's loop.
pub(crate) fn find_halfedge_from_vertex_in_face(
    brep: &BRep,
    face: FaceHandle,
    vertex: VertexHandle,
) -> Result<HalfEdgeHandle, String> {
    brep.faces
        .get(face)
        .ok_or_else(|| format!("face {face:?} not found"))?;
    // All loops: mef anchors sit on hole loops on pierced supports.
    for he in super::blend_topo_curved::face_all_loop_half_edges(brep, face) {
        if brep.half_edges[he].origin == vertex {
            return Ok(he);
        }
    }

    Err(format!(
        "no half-edge from vertex {vertex:?} found in face {face:?}"
    ))
}

/// Determine which of two faces is the corner triangle containing the vertex.
pub(crate) fn identify_corner_face(
    brep: &BRep,
    face_a: FaceHandle,
    face_b: FaceHandle,
    vertex: VertexHandle,
) -> Result<FaceHandle, String> {
    if face_loop_contains_vertex(brep, face_b, vertex)? {
        Ok(face_b)
    } else if face_loop_contains_vertex(brep, face_a, vertex)? {
        Ok(face_a)
    } else {
        Err(format!(
            "neither face {face_a:?} nor {face_b:?} contains vertex {vertex:?}"
        ))
    }
}

/// Check if a face's outer loop contains a vertex.
pub(crate) fn face_loop_contains_vertex(
    brep: &BRep,
    face: FaceHandle,
    vertex: VertexHandle,
) -> Result<bool, String> {
    let face_data = brep
        .faces
        .get(face)
        .ok_or_else(|| format!("face {face:?} not found"))?;
    let start_he = brep.loops[face_data.outer_loop].half_edge;

    let mut cursor = start_he;
    let max_iters = brep.half_edges.len() + 1;
    let mut iters = 0;
    loop {
        if brep.half_edges[cursor].origin == vertex {
            return Ok(true);
        }
        cursor = brep.half_edges[cursor].next;
        iters += 1;
        if cursor == start_he || iters >= max_iters {
            break;
        }
    }
    Ok(false)
}

/// Collect all edges incident to a vertex.
pub(crate) fn collect_edges_through_vertex(
    brep: &BRep,
    vertex: VertexHandle,
) -> Result<Vec<EdgeHandle>, String> {
    let outgoing = brep
        .vertices
        .get(vertex)
        .ok_or_else(|| format!("vertex {vertex:?} not found"))?
        .outgoing;

    if !brep.half_edges.contains_key(outgoing) {
        return Err(format!("vertex {vertex:?} has no valid outgoing half-edge"));
    }

    let mut edges = Vec::new();
    let mut seen = HashSet::default();
    let mut cursor = outgoing;
    let max_iters = brep.half_edges.len() + 1;
    let mut iters = 0;

    loop {
        let he = brep
            .half_edges
            .get(cursor)
            .ok_or_else(|| format!("half-edge {cursor:?} not found"))?;

        if seen.insert(he.edge) {
            edges.push(he.edge);
        }

        cursor = brep.half_edges[he.require_mate().map_err(|e| e.to_string())?].next;
        iters += 1;
        if cursor == outgoing || iters >= max_iters {
            break;
        }
    }

    Ok(edges)
}

/// Build `FilletSurfaceResult` list from edge geometries for blend boundary
/// computation.
pub(crate) fn build_fillet_surface_list(
    edge_indices: &[usize],
    edge_geometries: &[EdgeGeometry],
) -> Vec<FilletSurfaceResult> {
    edge_indices
        .iter()
        .filter_map(|&idx| {
            let eg = edge_geometries.get(idx)?;
            Some(FilletSurfaceResult {
                surface: eg.surface.clone(),
                trim_curve_1: eg.trim_3d_1.clone(),
                trim_curve_2: eg.trim_3d_2.clone(),
                continuity_downgrade: None,
            })
        })
        .collect()
}

#[cfg(test)]
#[path = "blend_topo_tests.rs"]
mod tests;
