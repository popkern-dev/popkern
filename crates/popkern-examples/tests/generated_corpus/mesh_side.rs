//! Which side of a closed mesh points lie on, for the generator's own
//! checks.

use popkern_core::geometry::{Point3, Vec3};
use popkern_mesh::TriMesh;

/// Three unrelated directions: a ray through a shared vertex or edge, such
/// as a cap fan's centre, can miscount one parity.
const DIRECTIONS: [Vec3; 3] = [
    Vec3 {
        x: 0.5773,
        y: 0.5774,
        z: 0.5775,
    },
    Vec3 {
        x: -0.2672,
        y: 0.8017,
        z: 0.5345,
    },
    Vec3 {
        x: 0.71,
        y: -0.1,
        z: 0.7,
    },
];

/// Whether `p` is inside a closed mesh: ray parity along three unrelated
/// directions, by majority. Many points of one mesh ask [`MeshSide`].
pub fn inside(mesh: &TriMesh, p: Point3) -> bool {
    let odd = |d: &&Vec3| {
        let hits = |t: &[usize; 3]| crosses(mesh, *t, p, **d);
        mesh.triangles.iter().filter(|t| hits(t)).count() % 2 == 1
    };
    DIRECTIONS.iter().filter(odd).count() >= 2
}

/// Whether the ray from `p` along `d` crosses the triangle
/// (Möller–Trumbore).
fn crosses(mesh: &TriMesh, t: [usize; 3], p: Point3, d: Vec3) -> bool {
    let [a, b, c] = t.map(|k| mesh.vertices[k].position);
    let (e1, e2) = (b - a, c - a);
    let h = d.cross(&e2);
    let det = e1.dot(&h);
    if det.abs() < 1e-18 {
        return false;
    }
    let f = 1.0 / det;
    let s = p - a;
    let u = f * s.dot(&h);
    if !(0.0..=1.0).contains(&u) {
        return false;
    }
    let q = s.cross(&e1);
    let w = f * d.dot(&q);
    w >= 0.0 && u + w <= 1.0 && f * e2.dot(&q) > 0.0
}

/// A closed mesh's triangles bucketed across each ray direction:
/// [`inside`]'s answer for many points (every vertex of one operand
/// against every triangle of the other was 74% of a torus and tube cell's
/// drawing, PK-1454).
pub struct MeshSide<'a> {
    mesh: &'a TriMesh,
    shadows: [Shadow; 3],
}

/// The triangles' boxes in the plane across one direction, by cell.
struct Shadow {
    across: [Vec3; 2],
    low: [f64; 2],
    cell: [f64; 2],
    side: usize,
    cells: Vec<Vec<usize>>,
}

impl Shadow {
    fn new(mesh: &TriMesh, d: Vec3) -> Self {
        let first = d
            .cross(&Vec3::new(1.0, 0.0, 0.0))
            .normalized()
            .unwrap_or(Vec3::new(0.0, 1.0, 0.0));
        let second = d.cross(&first).normalized().unwrap_or(first);
        let across = [first, second];
        let at = |k: usize| {
            let p = mesh.vertices[k].position;
            across.map(|e| Vec3::new(p.x, p.y, p.z).dot(&e))
        };
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for k in mesh.triangles.iter().flatten() {
            for (i, x) in at(*k).into_iter().enumerate() {
                (low[i], high[i]) = (low[i].min(x), high[i].max(x));
            }
        }
        let side = ((mesh.triangles.len() as f64).sqrt().ceil() as usize).clamp(1, 512);
        // A rounding's room round the mesh and round each triangle.
        let pad = 1e-9 * (high[0] - low[0]).max(high[1] - low[1]).max(1e-300);
        let low = low.map(|x| x - pad);
        let cell = [0, 1].map(|i| (high[i] + pad - low[i]) / side as f64);
        let mut shadow = Self {
            across,
            low,
            cell,
            side,
            cells: vec![Vec::new(); side * side],
        };
        for (n, t) in mesh.triangles.iter().enumerate() {
            let q = t.map(at);
            let range = |i: usize| {
                let lo = q.iter().map(|x| x[i]).fold(f64::INFINITY, f64::min) - pad;
                let hi = q.iter().map(|x| x[i]).fold(f64::NEG_INFINITY, f64::max) + pad;
                shadow.index(i, lo)..=shadow.index(i, hi)
            };
            let (columns, rows) = (range(0), range(1));
            for column in columns {
                for row in rows.clone() {
                    shadow.cells[column * side + row].push(n);
                }
            }
        }
        shadow
    }

    fn index(&self, axis: usize, x: f64) -> usize {
        // A negative quotient saturates to the first cell.
        (((x - self.low[axis]) / self.cell[axis]) as usize).min(self.side - 1)
    }

    /// The triangles a line through `p` can cross.
    fn over(&self, p: Point3) -> &[usize] {
        let v = Vec3::new(p.x, p.y, p.z);
        let [i, j] = [0, 1].map(|k| self.index(k, v.dot(&self.across[k])));
        &self.cells[i * self.side + j]
    }
}

impl<'a> MeshSide<'a> {
    pub fn new(mesh: &'a TriMesh) -> Self {
        Self {
            mesh,
            shadows: DIRECTIONS.map(|d| Shadow::new(mesh, d)),
        }
    }

    /// [`inside`] for `p`.
    pub fn inside(&self, p: Point3) -> bool {
        let odd = |(d, shadow): &(&Vec3, &Shadow)| {
            let hits = |n: &&usize| crosses(self.mesh, self.mesh.triangles[**n], p, **d);
            shadow.over(p).iter().filter(hits).count() % 2 == 1
        };
        DIRECTIONS.iter().zip(&self.shadows).filter(odd).count() >= 2
    }
}
