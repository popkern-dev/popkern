//! Which fragments of two face-adjacent cells share material across
//! their common face.
//!
//! - Material crosses a face exactly where clipped pieces have edges on
//!   it, and a triangle crossing the face leaves the same segment in
//!   both cells.
//! - A piece lying in the face plane belongs to the cell its material is
//!   in (the clipper's rule): its edges inside the face bound where that
//!   material crosses it.
//! - A piece lying on another wall of both cells (a solid face on a grid
//!   plane, crossing the face) continues as one planar sheet when the
//!   two cells' pieces share an edge on the face: the material behind
//!   the sheet is connected there.
//! - A face without crossing edges is all inside or all outside except
//!   where its material is bounded by walls on grid planes; a 4 × 4
//!   grid of face samples decides, each with material on both sides of
//!   the face (a slot's wall on the plane has it on one only, PK-1458).

use std::collections::{BTreeMap, BTreeSet};

use crate::clip::ClippedSolid;
use crate::grid::Grid;

use super::super::lattice::contains;
use super::{CellLabels, label_at};

/// Shared inputs of the touch evaluation.
pub(super) struct Context<'a> {
    /// The grid.
    pub grid: &'a Grid,
    /// The clipped solid.
    pub clipped: &'a ClippedSolid,
    /// Lattice labels of cells that were labelled.
    pub labels: &'a BTreeMap<usize, CellLabels>,
    /// Lattice depth.
    pub depth: u8,
    /// Fragment of each piece.
    pub piece_fragment: &'a [u8],
    /// Whether a cell is split into several entries.
    pub split: &'a dyn Fn(usize) -> bool,
}

/// A face between `lower` and `upper` (cell index, grid coordinates),
/// normal to `axis`.
pub(super) struct Face {
    /// The cell below the face.
    pub lower: (usize, [usize; 3]),
    /// The cell above the face.
    pub upper: (usize, [usize; 3]),
    /// The face's normal axis.
    pub axis: usize,
}

/// A piece edge on the face plane: its end points and fragment.
type FaceEdge = ([f64; 3], [f64; 3], u8);

/// Pairs (lower fragment, upper fragment) touching across `face`.
pub(super) fn touching(ctx: &Context<'_>, face: Face) -> BTreeSet<(u8, u8)> {
    let Face {
        lower: (c, ijk),
        upper: (d, o),
        axis,
    } = face;
    let grid = ctx.grid;
    let h = grid.cell_size();
    let tol = 1.0e-9 * h;
    let face_lo = grid.cell_min(o);
    let plane = face_lo[axis];
    // A split cell's fragment at `p` is its nearest label.
    let owner = |cell: usize, cijk: [usize; 3], p: [f64; 3]| -> u8 {
        ctx.labels
            .get(&cell)
            .filter(|_| (ctx.split)(cell))
            .map_or(0, |l| {
                label_at(grid, cijk, ctx.depth, &l.lattice, &l.slivers, p).saturating_sub(1)
            })
    };
    let face_hi = face_lo.map(|x| x + h);
    // A piece on a wall of both cells.
    let sheet_piece = |v: &[[f64; 3]]| {
        (0..3).filter(|&u| u != axis).any(|u| {
            [face_lo[u], face_hi[u]]
                .iter()
                .any(|&f| v.iter().all(|x| (x[u] - f).abs() <= tol))
        })
    };
    // An edge along the face's own boundary (a wall lying on a grid
    // plane, clipped at the face) is contact along a line, not across
    // the face.
    let along_face_boundary = |a: [f64; 3], b: [f64; 3]| {
        (0..3).filter(|&u| u != axis).any(|u| {
            [face_lo[u], face_hi[u]]
                .iter()
                .any(|&f| (a[u] - f).abs() <= tol && (b[u] - f).abs() <= tol)
        })
    };
    let on_face = |cell: usize| -> (Vec<FaceEdge>, Vec<FaceEdge>) {
        let pieces = &ctx.clipped.pieces;
        let lo = pieces.partition_point(|p| p.cell < cell);
        let hi = pieces.partition_point(|p| p.cell <= cell);
        let (mut edges, mut sheet) = (Vec::new(), Vec::new());
        for (i, piece) in pieces[lo..hi].iter().enumerate() {
            let v = piece.polygon.vertices();
            let fragment = ctx.piece_fragment.get(lo + i).copied().unwrap_or(0);
            for k in 0..v.len() {
                let (a, b) = (v[k], v[(k + 1) % v.len()]);
                if (a[axis] - plane).abs() > tol || (b[axis] - plane).abs() > tol {
                    continue;
                }
                if !along_face_boundary(a, b) {
                    edges.push((a, b, fragment));
                } else if sheet_piece(v) {
                    sheet.push((a, b, fragment));
                }
            }
        }
        (edges, sheet)
    };
    let ((ec, sc), (ed, sd)) = (on_face(c), on_face(d));
    let same = |p: [f64; 3], q: [f64; 3]| (0..3).all(|a| (p[a] - q[a]).abs() <= tol);
    let mut touching: BTreeSet<(u8, u8)> = BTreeSet::new();
    for (lower, upper) in [(&ec, &ed), (&sc, &sd)] {
        for (a1, b1, f1) in lower {
            for (a2, b2, f2) in upper {
                if (same(*a1, *a2) && same(*b1, *b2)) || (same(*a1, *b2) && same(*b1, *a2)) {
                    touching.insert((*f1, *f2));
                }
            }
        }
    }
    if touching.is_empty() {
        // Samples just inside both cells, off the column boundary the
        // containment ray's half-open rule decides.
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for j in 0..4 {
            for i in 0..4 {
                let mut above = face_lo;
                above[u] += (i as f64 + 0.5) * 0.25 * h;
                above[v] += (j as f64 + 0.5) * 0.25 * h;
                let mut below = above;
                above[axis] += 1.0e-6 * h;
                below[axis] -= 1.0e-6 * h;
                if contains(grid, ctx.clipped, ijk, below) && contains(grid, ctx.clipped, o, above)
                {
                    touching.insert((owner(c, ijk, below), owner(d, o, above)));
                }
            }
        }
    }
    // Slivers are thinner than the face samples' spacing: one reaching
    // the face touches the material across it at the middle of each of
    // its material boxes' footprints on the face, where there is any
    // (PH-060).
    let lattice_count = |l: &CellLabels| l.lattice.iter().copied().max().unwrap_or(0);
    for (cell, other, oijk, step, upper) in [(c, d, o, 1.0, false), (d, c, ijk, -1.0, true)] {
        let Some(l) = ctx.labels.get(&cell).filter(|_| (ctx.split)(cell)) else {
            continue;
        };
        for (k, sl) in l.slivers.iter().enumerate() {
            for (lo, hi) in sl.boxes_on(axis, plane, tol) {
                let mut p = [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
                p[axis] = plane + step * 1.0e-6 * h;
                if !contains(grid, ctx.clipped, oijk, p) {
                    continue;
                }
                let mine = lattice_count(l).saturating_add(k as u8);
                let theirs = owner(other, oijk, p);
                touching.insert(if upper {
                    (theirs, mine)
                } else {
                    (mine, theirs)
                });
            }
        }
    }
    touching
}
