//! Stage 2b.50: branch-point geometry helpers for multi-branch
//! enumeration on Levin quadric pairs.
//!
//! When the rank-2 fibre of the pencil decomposes into two real
//! planes, the two intersection branches each lie in one plane.
//! Both branches pass through the **branch points** — the points
//! where the kernel line of the rank-2 fibre meets the quadric
//! surfaces. These branch points serve as valid anchors for either
//! branch's `EdgeTriple` construction (they lie on both planes by
//! definition, and on the surface by construction).
//!
//! For Steinmetz (cyl_z radius 1, cyl_x radius 1):
//! - Plane normals: `(1,0,1,0)` and `(1,0,-1,0)`.
//! - Kernel line: the y-axis.
//! - Y-axis ∩ cyl_z = `(0, ±1, 0)` — the two branch points.
//!
//! These two points are the natural endpoints of either Steinmetz
//! ellipse arc.

#![allow(dead_code)]

use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::resolution::size_box_half;
use popkern_math::interval::Interval;
use popkern_math::roots::{Roots, real_roots};

/// The places where `a·t² + b·t + c = 0` on a line whose unit direction
/// makes `t` a length, ascending: two crossings, or the one place where
/// the line touches. None where the line lies in the surface, since no
/// place on it is then special.
fn places_on_line([a, b, c]: [Interval; 3], origin: Point3) -> Vec<f64> {
    // Anywhere in the size box from the line's own origin.
    let far =
        2.0 * (size_box_half() * 3.0_f64.sqrt() + (origin - Point3::new(0.0, 0.0, 0.0)).length());
    let equation = [c, b, a];
    match real_roots(&equation, Interval::spanning(-far, far)) {
        Ok(Roots::Brackets(found)) => found.iter().map(|r| r.place(&equation)).collect(),
        Ok(Roots::Everywhere) | Err(_) => Vec::new(),
    }
}

/// The dot product, enclosed.
fn dot(a: Vec3, b: Vec3) -> Interval {
    let term = |x: f64, y: f64| Interval::point(x) * Interval::point(y);
    term(a.x, b.x) + term(a.y, b.y) + term(a.z, b.z)
}

/// Line of intersection of two planes (each in 4-vector form
/// `n_x·x + n_y·y + n_z·z + d = 0`). Returns `(origin, dir)` with
/// `dir` unit-length. Returns `None` for parallel planes.
pub(crate) fn line_of_two_planes(p1: &[f64; 4], p2: &[f64; 4]) -> Option<(Point3, Vec3)> {
    let n1 = Vec3::new(p1[0], p1[1], p1[2]);
    let n2 = Vec3::new(p2[0], p2[1], p2[2]);
    let dir = n1.cross(&n2);
    let len = dir.length();
    if len < 1e-12 {
        return None;
    }
    let dir = dir * (1.0 / len);

    // Find a point on both planes by zeroing the coordinate axis most
    // parallel to `dir` and solving the resulting 2×2 linear system.
    let abs = [dir.x.abs(), dir.y.abs(), dir.z.abs()];
    let zero_idx = if abs[0] >= abs[1] && abs[0] >= abs[2] {
        0
    } else if abs[1] >= abs[2] {
        1
    } else {
        2
    };
    let (i, j) = match zero_idx {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let n1_arr = [p1[0], p1[1], p1[2]];
    let n2_arr = [p2[0], p2[1], p2[2]];
    let det = n1_arr[i] * n2_arr[j] - n1_arr[j] * n2_arr[i];
    if det.abs() < 1e-12 {
        return None;
    }
    let r1 = -p1[3];
    let r2 = -p2[3];
    let xi = (r1 * n2_arr[j] - r2 * n1_arr[j]) / det;
    let xj = (n1_arr[i] * r2 - n2_arr[i] * r1) / det;
    let mut origin = [0.0; 3];
    origin[i] = xi;
    origin[j] = xj;
    // origin[zero_idx] stays 0
    Some((Point3::new(origin[0], origin[1], origin[2]), dir))
}

/// Find where the parametric line `p(t) = origin + t·dir` meets a
/// quadric surface. Returns the real `t` roots (0, 1, or 2), ascending.
/// Supported quadrics: `Cylinder`, `Cone`, `Sphere`. Returns empty
/// vec for unsupported variants (Plane, Torus, NURBS).
pub(crate) fn line_meets_quadric_surface(
    origin: Point3,
    dir: Vec3,
    surf: &SurfaceGeometry,
) -> Vec<f64> {
    match surf {
        SurfaceGeometry::Cylinder {
            origin: o_c,
            axis,
            radius,
        } => {
            // |p − o_c|² − ((p − o_c)·a)² = r²
            let q = origin - *o_c;
            let (q_a, d_a) = (dot(q, *axis), dot(dir, *axis));
            let aa = dot(dir, dir) - d_a.sqr();
            let bb = (dot(q, dir) - q_a * d_a).scale(2.0);
            let cc = dot(q, q) - q_a.sqr() - Interval::point(*radius).sqr();
            places_on_line([aa, bb, cc], origin)
        }
        SurfaceGeometry::Cone {
            apex,
            axis,
            half_angle,
        } => {
            // ((p − apex)·a)² = cos²θ · |p − apex|²
            let cos2 = Interval::cos(Interval::point(*half_angle)).sqr();
            let q = origin - *apex;
            let (q_a, d_a) = (dot(q, *axis), dot(dir, *axis));
            let aa = d_a.sqr() - cos2 * dot(dir, dir);
            let bb = (q_a * d_a - cos2 * dot(q, dir)).scale(2.0);
            let cc = q_a.sqr() - cos2 * dot(q, q);
            places_on_line([aa, bb, cc], origin)
        }
        SurfaceGeometry::Sphere { center, radius, .. } => {
            // |p − c|² = r²
            let q = origin - *center;
            let bb = dot(q, dir).scale(2.0);
            let cc = dot(q, q) - Interval::point(*radius).sqr();
            places_on_line([dot(dir, dir), bb, cc], origin)
        }
        _ => Vec::new(),
    }
}

/// Synthesise `(start, end)` anchor points on the secondary plane
/// for Levin multi-branch enumeration. Returns the two branch points
/// — the intersections of the kernel line (= line common to both
/// fibre planes) with `surf`. These are guaranteed to lie on both
/// planes (by definition of the kernel) and on `surf` (by
/// construction), so they're valid anchors for the curve in either
/// plane.
///
/// Returns `None` if:
/// - the two planes are parallel (no kernel line),
/// - the kernel line meets `surf` in fewer than 2 points,
/// - or `surf` is a non-quadric variant.
pub(crate) fn branch_points_on_kernel_line(
    plane_a: &[f64; 4],
    plane_b: &[f64; 4],
    surf: &SurfaceGeometry,
) -> Option<(Point3, Point3)> {
    let (origin, dir) = line_of_two_planes(plane_a, plane_b)?;
    let ts = line_meets_quadric_surface(origin, dir, surf);
    let [low, high] = ts[..] else {
        return None;
    };
    Some((origin + dir * high, origin + dir * low))
}
