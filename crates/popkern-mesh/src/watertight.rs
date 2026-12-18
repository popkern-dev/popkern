//! The welded open-edge census: the watertightness measure every gate
//! uses (the part facade, the CLI, popkern live, the gallery).
//!
//! Vertices are welded within a tenth of the resolution (by proximity:
//! a point joins a welded vertex within that radius in its own or a
//! neighbouring grid cell, so two corners 4e-12 apart are one vertex
//! even where a grid line runs between them; a rounding grid split such
//! pairs at 1e-8 and read a dome's shared rim open) and an edge used by
//! exactly one triangle is open. A triangle with a non-finite corner is
//! a hole, not a degenerate sliver: its three edges count as open.
//! (Before this rule a mesh of NaN positions welded every vertex to one
//! key, dropped every triangle as degenerate, and reported 0 open
//! edges — a broken STEP import passed as watertight.)

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::geometry::Point3;

use crate::mesh::TriMesh;

/// Open edges of `mesh` after welding within a tenth of the resolution
/// (0 = watertight); every triangle with a non-finite corner adds three.
pub fn welded_open_edges(mesh: &TriMesh) -> usize {
    let radius = 0.1 * popkern_core::resolution::linear();
    let per = 1.0 / radius;
    let mut cells: HashMap<(i64, i64, i64), Vec<(Point3, usize)>> = HashMap::default();
    let mut next = 0usize;
    let mut id = |p: Point3| -> usize {
        let cell = |v: f64| (v * per).floor() as i64;
        let (cx, cy, cz) = (cell(p.x), cell(p.y), cell(p.z));
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(found) = cells
                        .get(&(cx + dx, cy + dy, cz + dz))
                        .and_then(|v| v.iter().find(|(q, _)| q.distance_to(&p) <= radius))
                    {
                        return found.1;
                    }
                }
            }
        }
        let k = next;
        next += 1;
        cells.entry((cx, cy, cz)).or_default().push((p, k));
        k
    };
    let finite = |p: &Point3| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
    let mut holes = 0;
    let mut counts: HashMap<(usize, usize), usize> = HashMap::default();
    for t in &mesh.triangles {
        let corners = [
            mesh.vertices[t[0]].position,
            mesh.vertices[t[1]].position,
            mesh.vertices[t[2]].position,
        ];
        if !corners.iter().all(finite) {
            holes += 3;
            continue;
        }
        let w = [id(corners[0]), id(corners[1]), id(corners[2])];
        if w[0] == w[1] || w[1] == w[2] || w[0] == w[2] {
            continue;
        }
        for (a, b) in [(w[0], w[1]), (w[1], w[2]), (w[2], w[0])] {
            *counts.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    holes + counts.values().filter(|&&c| c == 1).count()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::MeshVertex;
    use popkern_core::geometry::Vec3;

    fn vertex(x: f64, y: f64, z: f64) -> MeshVertex {
        MeshVertex {
            position: Point3::new(x, y, z),
            normal: Vec3::new(0.0, 0.0, 1.0),
            uv: (0.0, 0.0),
        }
    }

    /// Two triangles sharing an edge whose ends sit 4e-12 apart across a
    /// weld-grid line are one welded edge (a rounding grid split them).
    #[test]
    fn corners_a_hair_apart_across_a_grid_line_weld() {
        let cell = 0.1 * popkern_core::resolution::linear();
        let x = cell * 1000.0;
        let (a, b) = (x - 2e-12, x + 2e-12);
        let mesh = TriMesh {
            vertices: vec![
                vertex(a, 0.0, 0.0),
                vertex(0.0, 1.0, 0.0),
                vertex(0.0, 0.0, 0.0),
                vertex(b, 0.0, 0.0),
                vertex(0.0, 1.0, 0.0),
                vertex(1.0, 1.0, 0.0),
            ],
            triangles: vec![[0, 1, 2], [3, 5, 4]],
            ..TriMesh::default()
        };
        // Four open edges: the shared one is welded.
        assert_eq!(welded_open_edges(&mesh), 4);
    }

    #[test]
    fn a_nan_mesh_is_not_watertight() {
        let mesh = TriMesh {
            vertices: vec![
                vertex(f64::NAN, 0.0, 0.0),
                vertex(f64::NAN, 1.0, 0.0),
                vertex(f64::NAN, 0.0, 1.0),
            ],
            triangles: vec![[0, 1, 2]],
            ..TriMesh::default()
        };
        assert_eq!(welded_open_edges(&mesh), 3);
    }
}
