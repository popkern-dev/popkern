//! Motion-model arms of [`crate::max_safe`] (PK-328): first-order
//! vertex velocities for the pre-flight edge-collapse bound (the
//! thin-wall clearance sweep is `max_safe_wall`). Split from
//! `max_safe.rs` (500-line ratchet).

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::{Point3, Vec3, uv_projection};
use popkern_core::topology::{BRep, FaceHandle, VertexHandle};

/// Vertex → adjacent classified faces, in first-encounter order.
pub(crate) fn vertex_face_adjacency(brep: &BRep) -> HashMap<VertexHandle, Vec<FaceHandle>> {
    let mut adjacency: HashMap<VertexHandle, Vec<FaceHandle>> = HashMap::default();
    for (_, he) in &brep.half_edges {
        let Some(loop_data) = brep.loops.get(he.loop_) else {
            continue;
        };
        let faces = adjacency.entry(he.origin).or_default();
        if !faces.contains(&loop_data.face) {
            faces.push(loop_data.face);
        }
    }
    adjacency
}

/// First-order vertex velocities per unit offset distance: the
/// least-squares solution of `nᵢ·v = mᵢ` over the vertex's adjacent
/// faces (exact for plane triple points). A small ridge keeps
/// under-determined seam vertices at the minimal-norm solution.
pub(crate) fn vertex_velocities(
    brep: &BRep,
    motions: &HashMap<FaceHandle, f64>,
) -> HashMap<VertexHandle, Vec3> {
    let adjacency = vertex_face_adjacency(brep);

    let mut velocities = HashMap::default();
    for (vh, faces) in adjacency {
        let Some(vertex) = brep.vertices.get(vh) else {
            continue;
        };
        let p = vertex.position;
        // Normal equations AᵀA v = Aᵀ b over (n_f, m_f) rows.
        let mut ata = [[0.0f64; 3]; 3];
        let mut atb = [0.0f64; 3];
        let mut rows = 0usize;
        for fh in faces {
            let Some(&m) = motions.get(&fh) else { continue };
            let Some(face) = brep.faces.get(fh) else {
                continue;
            };
            let Some(sof) = face.surface.as_ref() else {
                continue;
            };
            let Some((u, v)) = uv_projection::project_point_to_uv(&sof.geometry, &p) else {
                continue;
            };
            let n_raw = sof.geometry.normal_at(u, v);
            let len = n_raw.length();
            if len < 1e-12 {
                continue;
            }
            let n = n_raw * (1.0 / len);
            let row = [n.x, n.y, n.z];
            for (r, &row_r) in row.iter().enumerate() {
                for (c, &row_c) in row.iter().enumerate() {
                    ata[r][c] += row_r * row_c;
                }
                atb[r] += row_r * m;
            }
            rows += 1;
        }
        if rows == 0 {
            continue;
        }
        for (r, row) in ata.iter_mut().enumerate() {
            row[r] += 1.0e-9; // ridge: minimal-norm on under-determined vertices
        }
        if let Some(v) = solve3(&ata, &atb) {
            velocities.insert(vh, v);
        }
    }
    velocities
}

/// Curved-aware refinement of a linear edge-collapse bound (PK-328):
/// the linear model reads normals at the ORIGINAL corner, but on
/// curved faces the recomputed vertex lands where the surface has
/// risen or fallen (measured: the wavy-plate bump's tails slow its
/// corner-edge shrink from rate 2.0 to 1.89 — a 5.5% bound error,
/// outside the slider-consistency pin). Re-solve both endpoint
/// vertices against the exact offset tangent planes at trial
/// distances and secant the signed chord projection to zero.
pub(crate) fn refine_edge_collapse_bound(
    brep: &BRep,
    adjacency: &HashMap<VertexHandle, Vec<FaceHandle>>,
    motions: &HashMap<FaceHandle, f64>,
    v0: VertexHandle,
    v1: VertexHandle,
    d_linear: f64,
) -> Option<f64> {
    let p0 = brep.vertices.get(v0)?.position;
    let p1 = brep.vertices.get(v1)?.position;
    let chord = p1 - p0;
    let len0 = chord.length();
    if len0 <= 0.0 {
        return None;
    }
    let dir = chord * (1.0 / len0);
    let shrink = |d: f64| -> Option<f64> {
        let q0 = vertex_at_distance(brep, adjacency, motions, v0, d)?;
        let q1 = vertex_at_distance(brep, adjacency, motions, v1, d)?;
        Some((q1 - q0).dot(&dir))
    };
    // Secant from the linear bound (where the linear model predicts
    // projection zero) and a nearby second point.
    let mut a = d_linear;
    let mut fa = shrink(a)?;
    let mut b = d_linear * 0.9;
    let mut fb = shrink(b)?;
    for _ in 0..6 {
        if (fa - fb).abs() < 1e-14 {
            break;
        }
        let c = a - fa * (a - b) / (fa - fb);
        // Keep iterates in a sane positive window around the estimate.
        let c = c.clamp(d_linear * 0.25, d_linear * 4.0);
        if (c - a).abs() < d_linear * 1e-6 {
            return Some(c);
        }
        b = a;
        fb = fa;
        a = c;
        fa = shrink(a)?;
    }
    (a > 0.0).then_some(a)
}

/// Solve one vertex position at offset distance `d`: iterate the
/// tangent-plane intersection of the adjacent faces' EXACT offsets
/// (`nᵢ·p = nᵢ·qᵢ + d·mᵢ`, with `qᵢ` the foot of the previous iterate
/// on the source surface). Exact for plane corners in one step;
/// converges on curved corners where the linear model is first-order.
fn vertex_at_distance(
    brep: &BRep,
    adjacency: &HashMap<VertexHandle, Vec<FaceHandle>>,
    motions: &HashMap<FaceHandle, f64>,
    vh: VertexHandle,
    d: f64,
) -> Option<Point3> {
    let faces = adjacency.get(&vh)?;
    let start = brep.vertices.get(vh)?.position;
    let mut p = start;
    let mut seeds: HashMap<FaceHandle, (f64, f64)> = HashMap::default();
    for _ in 0..4 {
        let mut ata = [[0.0f64; 3]; 3];
        let mut atb = [0.0f64; 3];
        let mut rows = 0usize;
        for &fh in faces {
            let Some(&m) = motions.get(&fh) else { continue };
            let Some(sof) = brep.faces.get(fh).and_then(|f| f.surface.as_ref()) else {
                continue;
            };
            let uv = match seeds.get(&fh) {
                Some(&(su, sv)) => {
                    uv_projection::project_point_to_uv_near(&sof.geometry, &p, su, sv)
                }
                None => uv_projection::project_point_to_uv(&sof.geometry, &p),
            };
            let Some((u, v)) = uv else { continue };
            seeds.insert(fh, (u, v));
            let q = sof.geometry.point_at(u, v);
            let n_raw = sof.geometry.normal_at(u, v);
            let n_len = n_raw.length();
            if n_len < 1e-12 {
                continue;
            }
            let n = n_raw * (1.0 / n_len);
            let rhs = n.dot(&(q - Point3::new(0.0, 0.0, 0.0))) + d * m;
            let row = [n.x, n.y, n.z];
            for (r, &row_r) in row.iter().enumerate() {
                for (c, &row_c) in row.iter().enumerate() {
                    ata[r][c] += row_r * row_c;
                }
                atb[r] += row_r * rhs;
            }
            rows += 1;
        }
        if rows == 0 {
            return None;
        }
        // Ridge toward the CURRENT iterate: under-determined vertices
        // (two-face seams) keep their tangential position instead of
        // drifting to the origin.
        let lambda = 1.0e-9;
        for (r, row) in ata.iter_mut().enumerate() {
            row[r] += lambda;
        }
        atb[0] += lambda * p.x;
        atb[1] += lambda * p.y;
        atb[2] += lambda * p.z;
        let v = solve3(&ata, &atb)?;
        p = Point3::new(v.x, v.y, v.z);
    }
    Some(p)
}

/// Solve a 3×3 linear system by Cramer's rule (`None` on a singular
/// matrix — the ridge above makes this unreachable in practice).
pub(crate) fn solve3(a: &[[f64; 3]; 3], b: &[f64; 3]) -> Option<Vec3> {
    let det = |m: &[[f64; 3]; 3]| -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    if d.abs() < 1e-30 {
        return None;
    }
    let mut out = [0.0f64; 3];
    for (k, o) in out.iter_mut().enumerate() {
        let mut m = *a;
        for r in 0..3 {
            m[r][k] = b[r];
        }
        *o = det(&m) / d;
    }
    Some(Vec3::new(out[0], out[1], out[2]))
}
