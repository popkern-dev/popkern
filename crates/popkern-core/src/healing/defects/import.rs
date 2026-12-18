//! Import-specific defect detection (Section 5.4).
//!
//! Detects defects that commonly occur during STEP/IGES import:
//! lost periodic topology (seam edges missing on cylinders, tori, etc.),
//! lost singularity edges, tolerances far from the model's, coordinate
//! artifacts, and representation discontinuities from format conversion.
//! Face orientation is validation's check; healing reads it from the
//! check report (FD2 S2).

use crate::geometry::curve::CurveGeometry;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;
use crate::topology::BRep;
use crate::validation::report::{EntityRef, KnotSite, QualityDefect};

/// Check for lost periodic topology on faces with periodic surfaces.
///
/// Periodic surfaces (cylinder, torus, cone, sphere) require seam edges
/// where both half-edges belong to the same face. When import translators
/// lose this topology, the face cannot be properly trimmed and
/// downstream operations may fail.
///
/// For each face with a periodic surface, walks the outer loop and checks
/// whether any edge has both half-edges belonging to the same face (a seam
/// edge). If no seam edge is found on a face whose surface is periodic in
/// at least one direction, a Warning is recorded.
pub fn check_lost_periodic_topology(brep: &BRep, out: &mut impl Extend<QualityDefect>) {
    for (face_handle, face_data) in &brep.faces {
        let Some(ref surface_on_face) = face_data.surface else {
            continue;
        };

        let (periodic_u, periodic_v) = surface_on_face.geometry.is_periodic();
        if !periodic_u && !periodic_v {
            continue;
        }

        // Walk the outer loop looking for a seam edge.
        let Some(loop_data) = brep.loops.get(face_data.outer_loop) else {
            continue;
        };

        let start_he = loop_data.half_edge;
        let mut cursor = start_he;
        let bound = brep.half_edges.len().max(1);
        let mut found_seam = false;

        for _ in 0..=bound {
            let Some(he) = brep.half_edges.get(cursor) else {
                break;
            };

            // A seam edge is one where both half-edges belong to the same face.
            if let Some(twin) = he.mate().and_then(|m| brep.half_edges.get(m)) {
                let twin_face = brep.loops.get(twin.loop_).map(|l| l.face);
                if twin_face == Some(face_handle) {
                    found_seam = true;
                    break;
                }
            }

            cursor = he.next;
            if cursor == start_he {
                break;
            }
        }

        if !found_seam {
            out.extend([QualityDefect::MissingSeam {
                face: face_handle,
                periodic_u,
                periodic_v,
            }]);
        }
    }
}

/// Check for lost singularity topology at surface poles (Section 5.4).
///
/// Surfaces with poles (sphere, cone) should have zero-length degenerate
/// edges at those poles. If the pole is within the face's parameter range
/// but no degenerate edge exists, the topology may have been corrupted
/// during import.
///
/// This is a heuristic check: not all spherical/conical faces necessarily
/// cover a pole. The check looks for faces whose outer loop vertex positions
/// are close to the pole location but lack a zero-length edge there.
pub fn check_lost_singularity_topology(brep: &BRep, out: &mut impl Extend<QualityDefect>) {
    for (face_handle, face_data) in &brep.faces {
        let Some(ref surface_on_face) = face_data.surface else {
            continue;
        };

        // The surface's singular points (poles, apexes), from the chart
        // service: any kind of surface, not a list of analytic ones.
        let singular: Vec<crate::geometry::Point3> =
            crate::geometry::chart::ChartDescriptor::of(&surface_on_face.geometry, &brep.tolerance)
                .singular_rows
                .iter()
                .map(|r| r.point)
                .collect();
        if singular.is_empty() {
            continue;
        }

        // Check if any outer loop vertex is near a singular point.
        let positions = brep.face_outer_loop_positions(face_handle);
        let has_zero_length_edge = has_zero_length_edge_in_loop(brep, face_data.outer_loop);

        for point in &singular {
            let near_singular = positions
                .iter()
                .any(|p| p.distance_to(point) <= brep.tolerance.linear());
            if near_singular && !has_zero_length_edge {
                out.extend([QualityDefect::MissingSingularityEdge {
                    face: face_handle,
                    at: *point,
                }]);
            }
        }
    }
}

/// Helper: check if a loop contains any zero-length edge (vertex distance < 1e-10).
fn has_zero_length_edge_in_loop(brep: &BRep, loop_handle: crate::topology::LoopHandle) -> bool {
    let Some(loop_data) = brep.loops.get(loop_handle) else {
        return false;
    };

    let start_he = loop_data.half_edge;
    if !brep.half_edges.contains_key(start_he) {
        return false;
    }

    let mut cursor = start_he;
    let bound = brep.half_edges.len().max(1);

    for _ in 0..=bound {
        let Some(he) = brep.half_edges.get(cursor) else {
            break;
        };
        let Some(twin) = he.mate().and_then(|m| brep.half_edges.get(m)) else {
            break;
        };

        if let (Some(v1), Some(v2)) = (brep.vertices.get(he.origin), brep.vertices.get(twin.origin))
            && v1.position.distance_to(&v2.position) < (1e-10 * crate::tuned_scale())
        {
            return true;
        }

        cursor = he.next;
        if cursor == start_he {
            break;
        }
    }

    false
}

/// Check for tolerance mismatch between model entities and BRep tolerance (Section 5.4).
///
/// Flags entities whose tracked tolerance is significantly larger or
/// smaller than the BRep's linear tolerance, suggesting the model was
/// imported from a system with different precision conventions.
pub fn check_tolerance_mismatch(
    brep: &BRep,
    tolerance: &Tolerance,
    out: &mut impl Extend<QualityDefect>,
) {
    let linear = tolerance.linear();

    // Collect (entity_ref, entity_tolerance) triples.
    let entities: Vec<(EntityRef, f64)> = brep
        .vertices
        .iter()
        .filter_map(|(h, v)| v.tolerance.map(|t| (EntityRef::Vertex(h), t)))
        .chain(
            brep.edges
                .iter()
                .filter_map(|(h, e)| e.tolerance.map(|t| (EntityRef::Edge(h), t))),
        )
        .chain(
            brep.faces
                .iter()
                .filter_map(|(h, f)| f.tolerance.map(|t| (EntityRef::Face(h), t))),
        )
        .collect();

    for (entity, tol) in entities {
        if tol > linear * 100.0 {
            out.extend([QualityDefect::CoarseTolerance {
                entity,
                tolerance: tol,
                model: linear,
            }]);
        } else if tol < linear * 0.01 {
            out.extend([QualityDefect::FineTolerance {
                entity,
                tolerance: tol,
                model: linear,
            }]);
        }
    }
}

/// Check for coordinate system artifacts (Section 5.4).
///
/// Detects vertices that are suspiciously close to zero in all coordinates
/// but not exactly zero, suggesting floating-point errors from coordinate
/// transformations during import. These near-origin vertices may indicate
/// that a transform collapsed geometry to the origin.
pub fn check_coordinate_artifacts(
    brep: &BRep,
    tolerance: &Tolerance,
    out: &mut impl Extend<QualityDefect>,
) {
    let linear_tol = tolerance.linear();

    for (vertex_handle, vertex) in &brep.vertices {
        let x = vertex.position.x.abs();
        let y = vertex.position.y.abs();
        let z = vertex.position.z.abs();

        // All coordinates are in (1e-15, linear_tolerance) — close to
        // zero but not exactly zero, suggesting a transform artifact.
        if x > 1e-15 && x < linear_tol && y > 1e-15 && y < linear_tol && z > 1e-15 && z < linear_tol
        {
            let dist = (x * x + y * y + z * z).sqrt();
            out.extend([QualityDefect::NearOrigin {
                vertex: vertex_handle,
                distance: dist,
                threshold: linear_tol,
            }]);
        }
    }
}

/// Check for representation discontinuities from format conversion (Section 5.4).
///
/// Detects NURBS curves and surfaces that have internal continuity
/// breaks at knot boundaries, which may indicate conversion artifacts
/// from rational-to-polynomial approximation or representation changes.
pub fn check_representation_discontinuities(
    brep: &BRep,
    _tolerance: &Tolerance,
    out: &mut impl Extend<QualityDefect>,
) {
    for (edge_handle, edge) in &brep.edges {
        if let Some(ref coe) = edge.curve
            && let CurveGeometry::Nurbs(nurbs) = &coe.geometry
        {
            emit_knot_defects(
                &nurbs.knots,
                nurbs.degree,
                KnotSite::Curve,
                EntityRef::Edge(edge_handle),
                out,
            );
        }
    }
    for (face_handle, face) in &brep.faces {
        if let Some(ref sof) = face.surface
            && let SurfaceGeometry::Nurbs(nurbs) = &sof.geometry
        {
            let entity = EntityRef::Face(face_handle);
            emit_knot_defects(
                &nurbs.knots_u,
                nurbs.degree_u,
                KnotSite::SurfaceU,
                entity,
                out,
            );
            emit_knot_defects(
                &nurbs.knots_v,
                nurbs.degree_v,
                KnotSite::SurfaceV,
                entity,
                out,
            );
        }
    }
}

/// Emit defect records for high-multiplicity interior knots.
fn emit_knot_defects(
    knots: &[f64],
    degree: usize,
    site: KnotSite,
    entity: EntityRef,
    out: &mut impl Extend<QualityDefect>,
) {
    for (knot_index, mult) in knot_multiplicities(knots, degree) {
        // C0 where the multiplicity reaches the degree, C1 one under it
        // (for degree two and up): the finding's severity reads which.
        if mult >= degree || (mult + 1 >= degree && degree >= 2) {
            out.extend([QualityDefect::KnotDiscontinuity {
                entity,
                site,
                knot_index,
                multiplicity: mult,
                degree,
            }]);
        }
    }
}

/// Compute the multiplicity of each distinct interior knot.
///
/// Interior knots are those not in the first `degree + 1` or last
/// `degree + 1` positions of the knot vector. Returns `(knot_index,
/// multiplicity)` pairs for each distinct interior knot.
fn knot_multiplicities(knots: &[f64], degree: usize) -> Vec<(usize, usize)> {
    let n = knots.len();
    let boundary = degree + 1;
    if n <= 2 * boundary || boundary >= n - boundary {
        return Vec::new();
    }
    let (start, end) = (boundary, n - boundary);
    let mut result = Vec::new();
    let mut i = start;
    while i < end {
        let val = knots[i];
        let mut m = 1;
        while i + m < end && (knots[i + m] - val).abs() < 1e-14 {
            m += 1;
        }
        result.push((i, m));
        i += m;
    }
    result
}

#[cfg(test)]
#[path = "import_tests.rs"]
mod tests;
