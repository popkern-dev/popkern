//! How deep one operand's boundary lies on the wrong side of the other's
//! about a scene's contact, read on the exact surfaces.
//!
//! The meshes say where to look: a sample's own triangle names its face
//! and starts its foot there, and the other mesh's triangles near it name
//! the faces it can stand against. Each foot a cold search over every
//! face of the body, a blended operand's scenes took hours to draw at the
//! metre resolution, which rejects most of them (PK-1454).

use std::collections::HashMap;

use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::uv_projection::project_point_to_uv_near;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, FaceHandle};
use popkern_core::validation::FaceUvContainment;
use popkern_mesh::TriMesh;

use super::geometry::{Grid, MeshSide};

/// Points a side of each triangle is divided into.
const DIVISIONS: usize = 6;

/// The greatest depth, over the points of either body's boundary within
/// `ball` of the contact, at which one lies on the side of the other it
/// must not: B's points inside A for an external touch, outside it for an
/// internal one (`contained`), and A's inside B for an external one. Zero
/// when none does; the first depth found past `limit` when one is. Read on
/// the surfaces within `reach` (some chord heights of the meshes).
pub fn deepest_about(
    a: (&BRep, &TriMesh),
    b: (&BRep, &TriMesh),
    region: (Point3, f64, f64),
    contained: bool,
    limit: f64,
) -> f64 {
    let wrong = if contained { 1.0 } else { -1.0 };
    let of_b = deepest(b, a, region, (wrong, limit));
    if contained || of_b > limit {
        of_b
    } else {
        of_b.max(deepest(a, b, region, (wrong, limit)))
    }
}

/// The greatest `wrong`-signed distance of `of`'s boundary points from
/// `to`'s faces (positive outside its material), or the first past
/// `limit`.
fn deepest(
    (of, mesh): (&BRep, &TriMesh),
    (to, to_mesh): (&BRep, &TriMesh),
    (c, r, reach): (Point3, f64, f64),
    (wrong, limit): (f64, f64),
) -> f64 {
    let mut worst = 0.0_f64;
    // Only points near the other mesh are read on the surfaces: `check`
    // decides the rest on the meshes.
    let grid = Grid::new(to_mesh, 2.0 * reach);
    let side = MeshSide::new(to_mesh);
    let mut senses = HashMap::new();
    for (t, &face) in mesh.triangles.iter().zip(&mesh.face_map) {
        let [p, q, s] = t.map(|i| mesh.vertices[i].position);
        let span = p
            .distance_to(&q)
            .max(q.distance_to(&s))
            .max(s.distance_to(&p));
        if p.distance_to(&c) > r + span {
            continue;
        }
        for i in 0..=DIVISIONS {
            for j in 0..=DIVISIONS - i {
                let (x, y) = (i as f64 / DIVISIONS as f64, j as f64 / DIVISIONS as f64);
                let m = p + (q - p) * x + (s - p) * y;
                if m.distance_to(&c) > r || grid.distance_within(m, reach).is_none() {
                    continue;
                }
                // The corner it lies nearest starts its foot: an
                // interpolated chart point would cross a seam.
                let corner = if x >= 0.5 {
                    t[1]
                } else if y >= 0.5 {
                    t[2]
                } else {
                    t[0]
                };
                let Some((m, _)) = foot((of, face), m, mesh.vertices[corner].uv, reach) else {
                    continue;
                };
                // The nearest triangle of each face near the point.
                let mut faces: Vec<(FaceHandle, usize, f64)> = Vec::new();
                grid.near(m, reach, |i, d| {
                    let f = to_mesh.face_map[i];
                    if d > reach {
                        return;
                    }
                    match faces.iter_mut().find(|x| x.0 == f) {
                        Some(x) if x.2 <= d => {}
                        Some(x) => (x.1, x.2) = (i, d),
                        None => faces.push((f, i, d)),
                    }
                });
                let nearest = faces
                    .iter()
                    .filter_map(|&(f, i, _)| {
                        let near = to_mesh.triangles[i].map(|k| &to_mesh.vertices[k]);
                        let start = near.iter().min_by(|a, b| {
                            a.position
                                .distance_to(&m)
                                .total_cmp(&b.position.distance_to(&m))
                        })?;
                        let (q, n) = foot((to, f), m, start.uv, reach)?;
                        Some((f, q, n))
                    })
                    .min_by(|a, b| a.1.distance_to(&m).total_cmp(&b.1.distance_to(&m)));
                let Some((f, q, n)) = nearest else {
                    continue;
                };
                let sense = *senses
                    .entry(f)
                    .or_insert_with(|| to.component_material_sense(f));
                let Some(sense) = sense else {
                    continue;
                };
                let d = (m - q).dot(&n) * sense.outward_multiplier();
                // Past the meshes' own error they must agree: where the
                // nearest place on `to` is an edge, the foot is another
                // face's and its side is not `to`'s.
                if d * wrong > worst && (d.abs() < 0.5 * reach || side.inside(m) == (d < 0.0)) {
                    worst = d * wrong;
                    if worst > limit {
                        return worst;
                    }
                }
            }
        }
    }
    worst
}

/// The foot of `p`, within `reach`, on `face` inside its trim, started
/// from `uv`, and the face's folded normal there.
fn foot(
    (body, face): (&BRep, FaceHandle),
    p: Point3,
    uv: (f64, f64),
    reach: f64,
) -> Option<(Point3, Vec3)> {
    let s = body.faces.get(face)?.surface.as_ref()?;
    let (u, v) = project_point_to_uv_near(&s.geometry, &p, uv.0, uv.1)?;
    let q = s.geometry.point_at(u, v);
    // Strictly inside: the trim's boundary band is ten tolerances wide,
    // and a point past a rim read as on it stood 5e-6 in the other body.
    let inside = q.distance_to(&p) <= reach
        && matches!(
            body.face_uv_trim_containment(face, &s.geometry, u, v),
            Some(FaceUvContainment::Interior)
        );
    if !inside {
        return None;
    }
    Some((q, s.folded_normal(u, v)?))
}
