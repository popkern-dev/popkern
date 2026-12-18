//! Conforming a fitted surface's boundary to the curve its edge holds
//! (FD3 S3, docs/architecture/fixed-resolution.md).
//!
//! A blend's corner cap is a polynomial patch whose boundary
//! approximates the strip's boundary curve (a circular or conic arc):
//! one Bezier per side cannot reproduce a rational arc, and the cap
//! misses the edge by 1e-7 to 1e-4 at unit scale. The kernel resolves
//! 1e-8, so the cap's boundary is refitted onto the edge: its knots are
//! refined along the boundary until a least-squares row reproduces the
//! edge curve within the tolerance asked, and the rows next to the
//! boundary move with it, so the cross-boundary derivatives (the cap's
//! G1 and G2 with the strip) are unchanged. The parameterisation is
//! unchanged (knot insertion is exact), so the face's pcurves stay valid.

use crate::geometry::Point3;
use crate::geometry::fitting::numerics::{BandRow, basis_function, solve_banded_system};
use crate::geometry::nurbs_surface::NurbsSurface;

/// A boundary iso-line of a NURBS surface's parameter domain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoundarySide {
    /// `u` at its minimum.
    UMin,
    /// `u` at its maximum.
    UMax,
    /// `v` at its minimum.
    VMin,
    /// `v` at its maximum.
    VMax,
}

/// Refinement levels tried (each halves every span along the boundary).
const MAX_LEVELS: usize = 9;

/// Rows next to the boundary that move with it, at most: three keep the
/// first and second cross derivatives.
const CARRIED_ROWS: usize = 3;

/// `surface` with its `side` boundary refitted onto `target` (a point
/// for each parameter along that boundary) within `tolerance`, or `None`
/// when no refinement reaches it. `target` must meet the boundary's own
/// ends (the corner vertices), which stay where they are.
pub fn conform_boundary(
    surface: &NurbsSurface,
    side: BoundarySide,
    target: &dyn Fn(f64) -> Point3,
    tolerance: f64,
) -> Option<NurbsSurface> {
    match side {
        BoundarySide::VMin => conform_v_side(surface, false, target, tolerance),
        BoundarySide::VMax => conform_v_side(surface, true, target, tolerance),
        BoundarySide::UMin => {
            conform_v_side(&surface.transposed(), false, target, tolerance).map(|s| s.transposed())
        }
        BoundarySide::UMax => {
            conform_v_side(&surface.transposed(), true, target, tolerance).map(|s| s.transposed())
        }
    }
}

/// The boundary at `v` minimum (or maximum, `far`), running along `u`.
fn conform_v_side(
    surface: &NurbsSurface,
    far: bool,
    target: &dyn Fn(f64) -> Point3,
    tolerance: f64,
) -> Option<NurbsSurface> {
    let mut s = surface.clone();
    for level in 0..MAX_LEVELS {
        if level > 0 {
            let mids = span_midpoints(&s.knots_u);
            s = s.insert_knots_u(&mids).ok()?;
        }
        let fitted = fit_row(&s, far, target)?;
        if row_error(&fitted, far, target) <= tolerance {
            return Some(fitted);
        }
    }
    None
}

/// The middle of every non-empty knot span.
fn span_midpoints(knots: &[f64]) -> Vec<f64> {
    knots
        .windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| 0.5 * (w[0] + w[1]))
        .collect()
}

/// Index of control point (`i` along u, `j` across) in `s`.
fn at(s: &NurbsSurface, i: usize, j: usize) -> usize {
    i * s.num_v + j
}

/// The boundary row's index across (0, or the last row when `far`).
fn row_index(s: &NurbsSurface, far: bool, k: usize) -> usize {
    if far { s.num_v - 1 - k } else { k }
}

/// The parameters the boundary row is fitted at: `2p + 2` a span.
fn fit_params(s: &NurbsSurface) -> Vec<f64> {
    let p = s.degree_u;
    let mut out = Vec::new();
    for w in s.knots_u.windows(2).filter(|w| w[1] > w[0]) {
        let n = 2 * p + 2;
        for k in 0..n {
            out.push(w[0] + (w[1] - w[0]) * k as f64 / n as f64);
        }
    }
    if let Some(&last) = s.knots_u.last() {
        out.push(last);
    }
    out
}

/// The rational basis of the boundary row at `u`: `N_i w_i / W`.
fn row_basis(s: &NurbsSurface, far: bool, u: f64) -> Vec<f64> {
    let j = row_index(s, far, 0);
    let raw: Vec<f64> = (0..s.num_u)
        .map(|i| basis_function(i, s.degree_u, u, &s.knots_u) * s.weights[at(s, i, j)])
        .collect();
    let total: f64 = raw.iter().sum();
    if total.abs() > 0.0 {
        raw.iter().map(|b| b / total).collect()
    } else {
        raw
    }
}

/// The boundary row's point at `u`.
fn row_point(s: &NurbsSurface, far: bool, u: f64) -> Point3 {
    let j = row_index(s, far, 0);
    let basis = row_basis(s, far, u);
    let mut p = [0.0; 3];
    for (i, b) in basis.iter().enumerate() {
        let c = s.control_points[at(s, i, j)];
        p[0] += b * c.x;
        p[1] += b * c.y;
        p[2] += b * c.z;
    }
    Point3::new(p[0], p[1], p[2])
}

/// Least squares for the boundary row's interior control points, its two
/// ends held at the target's ends; the next rows carry each move.
fn fit_row(s: &NurbsSurface, far: bool, target: &dyn Fn(f64) -> Point3) -> Option<NurbsSurface> {
    let n = s.num_u;
    if n < 3 {
        return None;
    }
    let (u0, u1) = (*s.knots_u.first()?, *s.knots_u.last()?);
    let j0 = row_index(s, far, 0);
    let mut fixed = s.clone();
    fixed.control_points[at(s, 0, j0)] = target(u0);
    fixed.control_points[at(s, n - 1, j0)] = target(u1);
    let params = fit_params(s);
    let unknowns = n - 2;
    let mut ata = vec![vec![0.0; unknowns]; unknowns];
    let mut atb = vec![[0.0; 3]; unknowns];
    for &u in &params {
        let basis = row_basis(s, far, u);
        let goal = target(u);
        let ends = [0, n - 1].map(|i| fixed.control_points[at(s, i, j0)]);
        let rest = [
            goal.x - basis[0] * ends[0].x - basis[n - 1] * ends[1].x,
            goal.y - basis[0] * ends[0].y - basis[n - 1] * ends[1].y,
            goal.z - basis[0] * ends[0].z - basis[n - 1] * ends[1].z,
        ];
        for a in 0..unknowns {
            let ba = basis[a + 1];
            if ba == 0.0 {
                continue;
            }
            for b in 0..unknowns {
                ata[a][b] += ba * basis[b + 1];
            }
            for c in 0..3 {
                atb[a][c] += ba * rest[c];
            }
        }
    }
    // The normal matrix is banded: a basis function overlaps `p` others
    // each way.
    let p = s.degree_u;
    let rows: Vec<BandRow> = (0..unknowns)
        .map(|a| {
            let start = a.saturating_sub(p);
            let end = (a + p + 1).min(unknowns);
            BandRow {
                start,
                vals: ata[a][start..end].to_vec(),
            }
        })
        .collect();
    let rhs: Vec<Vec<f64>> = (0..3).map(|c| atb.iter().map(|r| r[c]).collect()).collect();
    let solved = solve_banded_system(rows, &rhs).ok()?;
    let (x, y, z) = (&solved[0], &solved[1], &solved[2]);
    let carried = CARRIED_ROWS.min(s.num_v / 2).max(1);
    let mut out = fixed;
    for i in 0..n {
        let old = s.control_points[at(s, i, j0)];
        let new = if i == 0 || i == n - 1 {
            out.control_points[at(s, i, j0)]
        } else {
            Point3::new(x[i - 1], y[i - 1], z[i - 1])
        };
        let delta = new - old;
        out.control_points[at(s, i, j0)] = new;
        // The corner columns lie on the boundaries across: they keep
        // their own rows.
        if i == 0 || i == n - 1 {
            continue;
        }
        for k in 1..carried {
            let idx = at(s, i, row_index(s, far, k));
            out.control_points[idx] = out.control_points[idx] + delta;
        }
    }
    Some(out)
}

/// The worst distance from the boundary row to the target, sampled
/// between the fit's own parameters.
fn row_error(s: &NurbsSurface, far: bool, target: &dyn Fn(f64) -> Point3) -> f64 {
    let params = fit_params(s);
    params
        .windows(2)
        .flat_map(|w| [w[0], 0.5 * (w[0] + w[1])])
        .chain(params.last().copied())
        .map(|u| row_point(s, far, u).distance_to(&target(u)))
        .fold(0.0, f64::max)
}

#[cfg(test)]
#[path = "boundary_conform_tests.rs"]
mod tests;
