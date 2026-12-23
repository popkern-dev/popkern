//! Locating points in the active cells: display vertices (with their
//! inward normals, which pick the fragment a surface vertex bounds) and
//! interior points.

use crate::grid::Grid;
use crate::model::SolidMesh;
use crate::moments::SolidMoments;

/// Unit inward normal at each mesh vertex (area-weighted over its
/// triangles), to tell which fragment of a split cell a surface vertex
/// bounds.
pub(crate) fn vertex_inward(mesh: &SolidMesh) -> Vec<[f64; 3]> {
    let mut n = vec![[0.0; 3]; mesh.vertices.len()];
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| mesh.vertices[i as usize]);
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let x = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        for &i in t {
            for k in 0..3 {
                n[i as usize][k] -= x[k];
            }
        }
    }
    n.iter()
        .map(|x| {
            let l = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            if l > 0.0 { x.map(|c| c / l) } else { [0.0; 3] }
        })
        .collect()
}

/// Relative slack (of the cell size) within which a point beside a cell
/// plane counts as inside the cells on both sides: a surface vertex can
/// sit as far as the clipper moves a facet onto the plane, and its
/// material's cell on the other side.
const PLANE_SLACK: f64 = 1.5 * crate::clip::PLANE_SNAP;

/// Candidate cells along one axis for coordinate `x`: the cell holding
/// it and, within [`PLANE_SLACK`] of a plane, the one across; the one
/// `inward` points to first.
fn axis_candidates(grid: &Grid, axis: usize, x: f64, inward: f64) -> Vec<usize> {
    let t = (x - grid.origin()[axis]) / grid.cell_size();
    let n = grid.dims()[axis] as f64;
    let mut out: Vec<usize> = Vec::new();
    let order = if inward > 0.0 {
        [t + PLANE_SLACK, t, t - PLANE_SLACK]
    } else if inward < 0.0 {
        [t - PLANE_SLACK, t, t + PLANE_SLACK]
    } else {
        [t, t - PLANE_SLACK, t + PLANE_SLACK]
    };
    for f in order.map(f64::floor) {
        if f >= 0.0 && f < n && !out.contains(&(f as usize)) {
            out.push(f as usize);
        }
    }
    out
}

/// The active cell (index into the moments) containing `p`, and `p` in
/// its local coordinates; `inward` (the surface's inward normal at a
/// surface point) tells which side's cell holds the material of a
/// surface on a cell plane, and which fragment of a split cell it
/// bounds. Without it a point on a slot's wall may be read on the far
/// side of the slot.
pub(crate) fn locate(
    grid: &Grid,
    moments: &SolidMoments,
    p: [f64; 3],
    inward: Option<[f64; 3]>,
) -> Option<(usize, [f64; 3])> {
    let h = grid.cell_size();
    let n = inward.unwrap_or_default();
    let [cx, cy, cz] = [0, 1, 2].map(|a| axis_candidates(grid, a, p[a], n[a]));
    for &k in &cz {
        for &j in &cy {
            for &i in &cx {
                let Some(cell) = grid.cell_index([i, j, k]) else {
                    continue;
                };
                if let Some(entry) = moments.entry_at(grid, cell, p, inward) {
                    let lo = grid.cell_min([i, j, k]);
                    return Some((entry, [0, 1, 2].map(|a| 2.0 * (p[a] - lo[a]) / h - 1.0)));
                }
            }
        }
    }
    None
}
