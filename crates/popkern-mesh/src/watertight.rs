//! The welded open-edge census: the watertightness measure every gate
//! uses (the part facade, the CLI, popkern live, the gallery).
//!
//! Vertices are welded within a tenth of the resolution (by proximity,
//! so two corners 4e-12 apart are one vertex even where a grid line runs
//! between them: a rounding grid split such pairs at 1e-8 and read a
//! dome's shared rim open), transitively: every pair of points within
//! the radius is one vertex, whatever order they arrive in (a point
//! joining the first welded vertex in reach split a pile of corners
//! 1e-12 apart across two vertices: a healed box's cap read three edges
//! open). An edge used by exactly one triangle is open. A triangle with a non-finite corner is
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
    let weld = Weld::of(mesh);
    let id = |v: usize| weld.vertex(v);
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
        let w = [id(t[0]), id(t[1]), id(t[2])];
        if w[0] == w[1] || w[1] == w[2] || w[0] == w[2] {
            continue;
        }
        for (a, b) in [(w[0], w[1]), (w[1], w[2]), (w[2], w[0])] {
            *counts.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    holes + counts.values().filter(|&&c| c == 1).count()
}

/// Mesh vertices welded within a tenth of the resolution, transitively
/// (a union of every pair within the radius).
struct Weld {
    parent: Vec<usize>,
    /// Mesh vertex to its distinct position's index.
    position_of: Vec<usize>,
}

impl Weld {
    fn of(mesh: &TriMesh) -> Weld {
        let radius = 0.1 * popkern_core::resolution::linear();
        let per = 1.0 / radius;
        let finite = |p: &Point3| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
        // Bit-identical positions first: shared vertices are the common case.
        let mut exact: HashMap<[u64; 3], usize> = HashMap::default();
        let mut points: Vec<Point3> = Vec::new();
        let mut position_of = Vec::with_capacity(mesh.vertices.len());
        for v in &mesh.vertices {
            let p = v.position;
            let key = [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
            let next = points.len();
            let k = *exact.entry(key).or_insert(next);
            if k == next {
                points.push(p);
            }
            position_of.push(k);
        }
        let mut weld = Weld {
            parent: (0..points.len()).collect(),
            position_of,
        };
        let mut cells: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::default();
        for (k, p) in points.iter().enumerate() {
            if !finite(p) {
                continue;
            }
            let cell = |v: f64| (v * per).floor() as i64;
            let (cx, cy, cz) = (cell(p.x), cell(p.y), cell(p.z));
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let Some(near) = cells.get(&(cx + dx, cy + dy, cz + dz)) else {
                            continue;
                        };
                        for &q in near {
                            if points[q].distance_to(p) <= radius {
                                weld.union(q, k);
                            }
                        }
                    }
                }
            }
            cells.entry((cx, cy, cz)).or_default().push(k);
        }
        weld
    }

    fn root(&self, mut k: usize) -> usize {
        while self.parent[k] != k {
            k = self.parent[k];
        }
        k
    }

    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.root(a), self.root(b));
        if ra != rb {
            self.parent[ra.max(rb)] = ra.min(rb);
        }
    }

    /// The welded vertex of mesh vertex `v`.
    fn vertex(&self, v: usize) -> usize {
        self.root(self.position_of[v])
    }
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

    /// A vertex in reach of two welded points that are not in reach of
    /// each other is one vertex with both: joining the first welded
    /// vertex found left the third point apart, and the two copies of one
    /// triangle read four edges open.
    #[test]
    fn a_chain_of_points_in_reach_welds_as_one() {
        let r = 0.1 * popkern_core::resolution::linear();
        let mesh = TriMesh {
            vertices: vec![
                vertex(0.0, 0.0, 0.0),
                vertex(0.0, 2.0, 0.0),
                vertex(0.0, 0.0, 2.0),
                vertex(0.9 * r, 0.0, 0.0),
                vertex(1.8 * r, 0.0, 0.0),
                vertex(0.0, 1.0, 0.0),
                vertex(1.0, 0.0, 0.0),
            ],
            // The first triangle seats the far end of the chain first.
            triangles: vec![[0, 1, 2], [3, 5, 6], [4, 6, 5]],
            ..TriMesh::default()
        };
        // Only the first triangle's three edges are open.
        assert_eq!(welded_open_edges(&mesh), 3);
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
