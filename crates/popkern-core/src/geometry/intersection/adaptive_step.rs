//! The curvature of an intersection curve, from the second partials of its
//! surfaces: how long a march's first step may be.

use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// The curvature of the intersection curve of two surfaces at a point on
/// both: its curvature vector lies in the plane of the unit normals `n1`,
/// `n2` with components `κ1`, `κ2` along them, the surfaces' normal
/// curvatures along the curve's tangent `n1 × n2` (Meusnier), so
/// `|k|² = (κ1² + κ2² − 2 κ1 κ2 cos θ) / sin² θ`. `None` where the normals
/// are parallel to rounding or a chart is degenerate. Measured: a cone met
/// 1e-5 deep by a cylinder of radius 8e-4 crosses it in a lens whose tips
/// bend ten times harder than the surfaces' curvatures sum to, and a march
/// stepping by that sum cut 1e-5 across each tip (scene 1029).
pub(crate) fn curve_curvature(
    (s1, uv1): (&SurfaceGeometry, (f64, f64)),
    (s2, uv2): (&SurfaceGeometry, (f64, f64)),
) -> Option<f64> {
    let n1 = s1.normal_at(uv1.0, uv1.1).normalized()?;
    let n2 = s2.normal_at(uv2.0, uv2.1).normalized()?;
    let cross = n1.cross(&n2);
    let sin = cross.length();
    if sin < 1e-12 {
        return None;
    }
    let t = cross * (1.0 / sin);
    let k1 = normal_curvature_along(s1, uv1, &n1, &t)?;
    let k2 = normal_curvature_along(s2, uv2, &n2, &t)?;
    let cos = n1.dot(&n2);
    let squared = (k1 * k1 + k2 * k2 - 2.0 * k1 * k2 * cos).max(0.0);
    Some(squared.sqrt() / sin)
}

/// The normal curvature of `surface` at `uv` along the unit tangent `t`:
/// `II(d, d) / I(d, d)` for the chart direction `d` whose image is `t`.
fn normal_curvature_along(
    surface: &SurfaceGeometry,
    (u, v): (f64, f64),
    n: &Vec3,
    t: &Vec3,
) -> Option<f64> {
    let su = surface.partial_u(u, v);
    let sv = surface.partial_v(u, v);
    let (e, f, g) = (su.dot(&su), su.dot(&sv), sv.dot(&sv));
    let det = e * g - f * f;
    if det.abs() <= 1e-24 * (e * g).max(f64::MIN_POSITIVE) {
        return None;
    }
    let (tu, tv) = (t.dot(&su), t.dot(&sv));
    let du = (g * tu - f * tv) / det;
    let dv = (e * tv - f * tu) / det;
    let first = e * du * du + 2.0 * f * du * dv + g * dv * dv;
    if first <= 0.0 {
        return None;
    }
    let second = surface.second_partial_uu(u, v).dot(n) * du * du
        + 2.0 * surface.second_partial_uv(u, v).dot(n) * du * dv
        + surface.second_partial_vv(u, v).dot(n) * dv * dv;
    Some(second / first)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Point3;

    /// Two cylinders of radius 1 whose axes cross square at distance
    /// `1 + 1` touch at a point; at offset `d` below that they meet in a
    /// curve whose curvature at its tip (on the common perpendicular, the
    /// curve running along neither axis) is far above the sum 2.
    #[test]
    fn a_shallow_crossing_bends_harder_than_its_surfaces() {
        let a = SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 1.0,
        };
        // A plane y = 1 - d cuts the cylinder x-axis r=1 in two lines; a
        // sphere of radius 1 centred at (0, 2 - d, 0) cuts it in a small
        // loop round the top whose curvature is ~1/sqrt(d).
        let d: f64 = 1e-4;
        let b = SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 2.0 - d, 0.0),
            radius: 1.0,
            axis: Vec3::new(0.0, 0.0, 1.0),
        };
        // A point of the loop: x = 0 plane, the circles y^2 + z^2 = 1 and
        // (y - (2 - d))^2 + z^2 = 1 meet at y = (2 - d) / 2.
        let y = (2.0 - d) / 2.0;
        let z = (1.0 - y * y).sqrt();
        let p = Point3::new(0.0, y, z);
        let uv1 = a.closest_point(&p).expect("on the cylinder");
        let uv2 = b.closest_point(&p).expect("on the sphere");
        let k = curve_curvature((&a, uv1), (&b, uv2)).expect("transversal");
        assert!(k > 10.0, "curve curvature {k}");
    }

    /// Steeply met, the curve's curvature is no more than the sum: two
    /// cylinders of radius 1 crossing square through each other's axes
    /// at a point of the plane x = 0.
    #[test]
    fn a_square_crossing_keeps_the_curvature_sum() {
        let a = SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 1.0,
        };
        let b = SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 2.0,
        };
        // On both: x^2 + y^2 = 1, y^2 + z^2 = 4 at x = 1, y = 0, z = 2.
        let p = Point3::new(1.0, 0.0, 2.0);
        let uv1 = a.closest_point(&p).expect("on a");
        let uv2 = b.closest_point(&p).expect("on b");
        let k = curve_curvature((&a, uv1), (&b, uv2)).expect("transversal");
        assert!(k <= 1.0 + 0.5 + 1e-9, "curve curvature {k}");
    }
}
