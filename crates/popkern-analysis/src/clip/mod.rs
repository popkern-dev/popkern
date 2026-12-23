//! The triangle-to-cell facet clipper: one geometry for every surface
//! integral (cross-cutting Thread 1).
//!
//! Every triangle of a solid is clipped to each grid cell it crosses.
//! The resulting facet pieces carry their cell, face, triangle, area
//! and the triangle's unit normal. The moment rasteriser, loads,
//! supports and Robin terms all integrate over these same pieces.
//!
//! A facet lying on a grid plane belongs to the cell its own material is
//! in (its normal points out of it), so it is counted once and never
//! handed across a gap to the cell of another part. A facet within
//! [`PLANE_SNAP`] of a plane is on it: `snapped` moves the solid's
//! vertices there, all facets together, so the surface stays closed.
//! Pieces are ordered by (cell, triangle).

pub mod polygon;

use std::borrow::Cow;

use crate::grid::Grid;
use crate::model::{FaceId, SolidMesh};

pub use polygon::{MAX_VERTICES, Polygon};

use polygon::{cross, sub};

/// One triangle's part inside one cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FacetPiece {
    /// Linear index of the cell.
    pub cell: usize,
    /// Index of the source triangle in the solid.
    pub triangle: u32,
    /// Face of the source triangle.
    pub face: FaceId,
    /// The clipped polygon, in the triangle's winding order.
    pub polygon: Polygon,
    /// Area of the polygon.
    pub area: f64,
    /// Unit outward normal of the source triangle.
    pub normal: [f64; 3],
}

/// All facet pieces of one solid.
#[derive(Debug, Clone, PartialEq)]
pub struct ClippedSolid {
    /// Pieces ordered by (cell, triangle).
    pub pieces: Vec<FacetPiece>,
    /// Triangles skipped because they have zero area.
    pub degenerate_triangles: usize,
    /// The volume the clipped surface encloses: the mesh's own, but for
    /// facets moved onto grid planes.
    pub enclosed_volume: f64,
}

/// Why a solid could not be clipped.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ClipError {
    /// A triangle reaches outside the grid.
    #[error("triangle {triangle} reaches outside the grid")]
    OutsideGrid {
        /// The triangle.
        triangle: u32,
    },
    /// A triangle index is out of range or the mesh is malformed.
    #[error("triangle {triangle} references a missing vertex or face tag")]
    Malformed {
        /// The triangle.
        triangle: u32,
    },
}

/// Inclusive cell range on one axis covering [lo, hi], widened by one
/// cell each side (clamped) so points on cell planes are never missed.
fn axis_range(grid: &Grid, axis: usize, lo: f64, hi: f64) -> Option<(usize, usize)> {
    let h = grid.cell_size();
    let o = grid.origin()[axis];
    let n = grid.dims()[axis];
    let first = ((lo - o) / h).floor();
    let last = ((hi - o) / h).floor();
    if !(first.is_finite() && last.is_finite()) || first < 0.0 || last >= n as f64 {
        return None;
    }
    let first = (first as usize).saturating_sub(1);
    let last = (last as usize + 1).min(n - 1);
    Some((first, last))
}

/// Clips `polygon` (unit outward `normal`) to the closed box of cell
/// `ijk`. A polygon lying on one of the cell's planes is the cell's only
/// when its material is on the cell's side.
pub fn clip_to_cell(grid: &Grid, ijk: [usize; 3], polygon: &Polygon, normal: [f64; 3]) -> Polygon {
    let lo = grid.cell_min(ijk);
    let hi = grid.cell_min([ijk[0] + 1, ijk[1] + 1, ijk[2] + 1]);
    let mut p = *polygon;
    for axis in 0..3 {
        p = p.clip(axis, lo[axis], true);
        if p.is_empty() {
            return p;
        }
        p = p.clip(axis, hi[axis], false);
        if p.is_empty() {
            return p;
        }
    }
    let across = |axis: usize| {
        (p.lies_on(axis, lo[axis]) && normal[axis] > 0.0)
            || (p.lies_on(axis, hi[axis]) && normal[axis] < 0.0)
    };
    if (0..3).any(across) {
        return Polygon::empty();
    }
    p
}

/// How far from a grid plane a facet may lie and be on it, in cell
/// sizes. Beyond the 1e-6 of a cell at which the fragments of a cell
/// are probed on either side of its walls: nearer, a wall lies between a
/// probe and the plane, and the probe finds the wrong material.
pub const PLANE_SNAP: f64 = 2.0e-6;

/// Per axis, the grid plane all of `v` lies on (to [`PLANE_SNAP`]).
fn planes_of(grid: &Grid, v: &[[f64; 3]; 3]) -> [Option<f64>; 3] {
    let (h, origin) = (grid.cell_size(), grid.origin());
    std::array::from_fn(|axis| {
        // As `Grid::cell_min` places the plane.
        let plane = origin[axis] + h * ((v[0][axis] - origin[axis]) / h).round();
        v.iter()
            .all(|p| (p[axis] - plane).abs() <= PLANE_SNAP * h)
            .then_some(plane)
    })
}

/// `solid` with the vertices of every facet on a grid plane moved
/// exactly onto it.
fn snapped<'a>(grid: &Grid, solid: &'a SolidMesh) -> Cow<'a, SolidMesh> {
    let mut out = Cow::Borrowed(solid);
    for corners in &solid.triangles {
        let [Some(a), Some(b), Some(c)] = corners.map(|i| solid.vertices.get(i as usize)) else {
            continue;
        };
        for (axis, plane) in planes_of(grid, &[*a, *b, *c]).into_iter().enumerate() {
            let Some(plane) = plane else {
                continue;
            };
            for &i in corners {
                if solid.vertices[i as usize][axis] != plane {
                    out.to_mut().vertices[i as usize][axis] = plane;
                }
            }
        }
    }
    out
}

/// Clips triangle `v` (index and face `source`) to the cells of `grid`,
/// appending its pieces; `false` when it has zero area.
pub fn clip_triangle(
    grid: &Grid,
    (triangle, face): (u32, FaceId),
    mut v: [[f64; 3]; 3],
    pieces: &mut Vec<FacetPiece>,
) -> Result<bool, ClipError> {
    for (axis, plane) in planes_of(grid, &v).into_iter().enumerate() {
        if let Some(plane) = plane {
            v.iter_mut().for_each(|p| p[axis] = plane);
        }
    }
    let n = cross(sub(v[1], v[0]), sub(v[2], v[0]));
    let length = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    if length == 0.0 {
        return Ok(false);
    }
    let normal = n.map(|c| c / length);
    let source = Polygon::triangle(v[0], v[1], v[2]);
    let mut range = [(0, 0); 3];
    for (axis, r) in range.iter_mut().enumerate() {
        let lo = v.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
        let hi = v.iter().map(|p| p[axis]).fold(f64::NEG_INFINITY, f64::max);
        *r = axis_range(grid, axis, lo, hi).ok_or(ClipError::OutsideGrid { triangle })?;
    }
    for k in range[2].0..=range[2].1 {
        for j in range[1].0..=range[1].1 {
            for i in range[0].0..=range[0].1 {
                let polygon = clip_to_cell(grid, [i, j, k], &source, normal);
                if polygon.len() < 3 {
                    continue;
                }
                let area = polygon.area();
                if area > 0.0 {
                    let cell = grid
                        .cell_index([i, j, k])
                        .ok_or(ClipError::OutsideGrid { triangle })?;
                    pieces.push(FacetPiece {
                        cell,
                        triangle,
                        face,
                        polygon,
                        area,
                        normal,
                    });
                }
            }
        }
    }
    Ok(true)
}

/// Clips every triangle of `solid` to the cells of `grid`.
pub fn clip_solid(grid: &Grid, solid: &SolidMesh) -> Result<ClippedSolid, ClipError> {
    let solid = snapped(grid, solid);
    let mut pieces = Vec::new();
    let mut degenerate_triangles = 0;
    for (t, corners) in solid.triangles.iter().enumerate() {
        let triangle = t as u32;
        let malformed = ClipError::Malformed { triangle };
        let face = *solid.triangle_face.get(t).ok_or(malformed.clone())?;
        let mut v = [[0.0; 3]; 3];
        for (slot, &i) in v.iter_mut().zip(corners) {
            *slot = *solid.vertices.get(i as usize).ok_or(malformed.clone())?;
        }
        if !clip_triangle(grid, (triangle, face), v, &mut pieces)? {
            degenerate_triangles += 1;
        }
    }
    // Stable: equal cells keep triangle order.
    pieces.sort_by_key(|p| p.cell);
    Ok(ClippedSolid {
        pieces,
        degenerate_triangles,
        enclosed_volume: solid.enclosed_volume(),
    })
}

#[cfg(test)]
#[path = "clip_tests.rs"]
mod clip_tests;
