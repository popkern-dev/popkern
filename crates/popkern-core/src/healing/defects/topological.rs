//! Topological quality detection (Section 5.1): loops whose
//! non-adjacent edges pass within the tolerance.
//!
//! Closure, pairing, cycles, vertex consistency, manifoldness,
//! orientation, watertightness and hole winding are validation's checks;
//! healing reads their typed findings from the check report (FD2 S2:
//! the wrappers that flattened them to strings, and a second hole-winding
//! test on projected polygons, are gone).

use crate::geometry::curve::CurveEval;
use crate::tolerance::Tolerance;
use crate::topology::BRep;
use crate::validation::report::QualityDefect;

/// Check boundary simplicity -- no wire loop self-intersects (Section 5.1.2).
///
/// For each loop, samples edge curves at several points and checks whether
/// any pair of non-adjacent edge segments comes within tolerance of each other.
/// This is a simplified check using point sampling rather than exact
/// curve-curve intersection.
pub fn check_boundary_simplicity(
    brep: &BRep,
    tolerance: &Tolerance,
    out: &mut impl Extend<QualityDefect>,
) {
    const SAMPLES_PER_EDGE: usize = 4;

    for (loop_handle, loop_data) in &brep.loops {
        // Collect (edge_handle, sample_points, origin_vertex, end_vertex) per edge.
        let mut edge_samples: Vec<(
            crate::topology::EdgeHandle,
            Vec<crate::geometry::Point3>,
            crate::topology::VertexHandle,
            crate::topology::VertexHandle,
        )> = Vec::new();

        let start_he = loop_data.half_edge;
        let mut cursor = start_he;
        let bound = brep.half_edges.len().max(1);

        for _ in 0..=bound {
            let Some(he) = brep.half_edges.get(cursor) else {
                break;
            };

            let origin_v = he.origin;
            // End vertex is the origin of the next half-edge.
            let end_v = brep
                .half_edges
                .get(he.next)
                .map(|next_he| next_he.origin)
                .unwrap_or(origin_v);

            let edge_handle = he.edge;
            let mut points = Vec::new();

            if let Some(edge_data) = brep.edges.get(edge_handle)
                && let Some(ref curve_on_edge) = edge_data.curve
            {
                let t0 = curve_on_edge.t_start;
                let t1 = curve_on_edge.t_end;
                for k in 0..SAMPLES_PER_EDGE {
                    let frac = (k as f64 + 0.5) / SAMPLES_PER_EDGE as f64;
                    let t = t0 + (t1 - t0) * frac;
                    points.push(curve_on_edge.geometry.point_at(t));
                }
            }

            edge_samples.push((edge_handle, points, origin_v, end_v));

            cursor = he.next;
            if cursor == start_he {
                break;
            }
        }

        // Check all pairs of non-adjacent edges for proximity.
        let n = edge_samples.len();
        for i in 0..n {
            for j in (i + 2)..n {
                // Skip adjacent edges (they share a vertex).
                if i == 0 && j == n - 1 {
                    continue; // first and last edges are adjacent in a loop
                }
                let (_, ref pts_a, _, _) = edge_samples[i];
                let (_, ref pts_b, _, _) = edge_samples[j];
                let lin_sq = tolerance.linear() * tolerance.linear();
                for pa in pts_a {
                    for pb in pts_b {
                        if crate::adaptive_precision::adaptive_dist_sq_lt(
                            (pa.x, pa.y, pa.z),
                            (pb.x, pb.y, pb.z),
                            lin_sq,
                        ) {
                            out.extend([QualityDefect::LoopNearSelfContact {
                                loop_: loop_handle,
                                edges: (edge_samples[i].0, edge_samples[j].0),
                                distance: pa.distance_to(pb),
                                tolerance: tolerance.linear(),
                            }]);
                            // One defect per loop is enough for this pair.
                            break;
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
#[path = "topological_tests.rs"]
mod tests;
