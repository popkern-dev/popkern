//! Curvature-based adaptive step size for intersection curve marching.
//!
//! Uses second fundamental form information (via `second_partial_*`) to
//! estimate the maximum curvature of the intersection curve at a point.
//! The step size is inversely proportional to the curvature: smaller steps
//! in high-curvature regions, larger in flat regions.

use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// Estimate the curvature of the intersection curve from surface curvatures.
///
/// Uses the principal curvatures of both surfaces at the intersection point
/// to bound the intersection curve curvature. The intersection curve curvature
/// is bounded by the sum of the maximum principal curvatures of both surfaces.
///
/// Returns the estimated curvature magnitude (always non-negative).
pub(crate) fn estimate_intersection_curvature(
    surface1: &SurfaceGeometry,
    u1: f64,
    v1: f64,
    surface2: &SurfaceGeometry,
    u2: f64,
    v2: f64,
) -> f64 {
    let kmax1 = max_normal_curvature(surface1, u1, v1);
    let kmax2 = max_normal_curvature(surface2, u2, v2);

    // The sum of the surfaces' curvatures bounds the curve's only where
    // they meet steeply: met shallowly the curve bends far harder (a lens
    // tip), so the curve's own curvature is taken where it is larger.
    let sum = kmax1 + kmax2;
    curve_curvature((surface1, (u1, v1)), (surface2, (u2, v2))).map_or(sum, |k| k.max(sum))
}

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

/// Compute the maximum normal curvature of a surface at (u, v).
///
/// Uses the eigenvalues of the shape operator (second fundamental form / first
/// fundamental form). For numerical stability, uses a simplified estimate:
/// max(|Suu|, |Svv|, |Suv|) / min(|Su|, |Sv|)^2
fn max_normal_curvature(surface: &SurfaceGeometry, u: f64, v: f64) -> f64 {
    let su = surface.partial_u(u, v);
    let sv = surface.partial_v(u, v);

    let su_len = su.length();
    let sv_len = sv.length();

    // Degenerate surface point — can't compute curvature
    if su_len < (1e-12 * crate::tuned_scale()) || sv_len < (1e-12 * crate::tuned_scale()) {
        return 0.0;
    }

    let suu = surface.second_partial_uu(u, v);
    let suv = surface.second_partial_uv(u, v);
    let svv = surface.second_partial_vv(u, v);

    let n = su.cross(&sv);
    let n_len = n.length();
    if n_len < (1e-12 * crate::tuned_scale().powi(2)) {
        return 0.0;
    }
    let n_unit = n * (1.0 / n_len);

    // Second fundamental form coefficients: L, M, N
    let big_l = suu.dot(&n_unit);
    let big_m = suv.dot(&n_unit);
    let big_n = svv.dot(&n_unit);

    // First fundamental form coefficients: E, F, G
    let big_e = su.dot(&su);
    let big_f = su.dot(&sv);
    let big_g = sv.dot(&sv);

    // Principal curvatures are eigenvalues of the shape operator:
    // det(L-κE, M-κF; M-κF, N-κG) = 0
    // => (EG-F²)κ² - (EN+GL-2FM)κ + (LN-M²) = 0
    let denom = big_e * big_g - big_f * big_f;
    // EG - F^2 is a length to the fourth (fixed-resolution.md S2).
    if denom.abs() < 1e-20 * crate::tuned_scale().powi(4) {
        return 0.0;
    }

    let trace = (big_e * big_n + big_g * big_l - 2.0 * big_f * big_m) / denom;
    let det = (big_l * big_n - big_m * big_m) / denom;

    // κ = (trace ± sqrt(trace² - 4*det)) / 2
    let discriminant = trace * trace - 4.0 * det;
    if discriminant < 0.0 {
        // Complex eigenvalues shouldn't happen for real surfaces, but be safe
        return trace.abs() * 0.5;
    }

    let sqrt_d = discriminant.sqrt();
    let k1 = (trace + sqrt_d) * 0.5;
    let k2 = (trace - sqrt_d) * 0.5;

    k1.abs().max(k2.abs())
}

/// The march's step ceiling past `cap`: half the chord-sag bound of the
/// intersection curve, √(tol/κ), its curvature bounded by the surfaces'
/// `curvature` (k1 + k2) over the sine of their angle (Meusnier: the
/// curve bends a surface's normal curvature over the sine of the angle
/// it makes with that surface's normal). `cap` where unmeasured. A fixed
/// cap of 16 x 1000 tolerances ran a 7331-long branch out of its step
/// budget at a thousandfold (1063); the whole sag bound let a record
/// drift 4.8e-7 off a surface met shallowly (1061); k1 + k2 alone read a
/// sphere x NURBS lens loop 0.3 across as 1/1000 curved (766).
pub(crate) fn sag_step_ceiling(
    (s1, uv1): (&SurfaceGeometry, (f64, f64)),
    (s2, uv2): (&SurfaceGeometry, (f64, f64)),
    curvature: f64,
    tolerance: f64,
    cap: f64,
) -> f64 {
    let sin = s1
        .normal_at(uv1.0, uv1.1)
        .normalized()
        .zip(s2.normal_at(uv2.0, uv2.1).normalized())
        .map_or(0.0, |(a, b)| a.cross(&b).length());
    if curvature > 1e-12 && sin > 0.0 {
        cap.max((tolerance * sin / curvature).sqrt())
    } else {
        cap
    }
}

/// Compute the adaptive step size given the intersection curvature.
///
/// The step is chosen so that the chord deviation (sag) from the true curve
/// is approximately `tolerance / 2`. For a circular arc of radius R = 1/κ,
/// the sag for a chord of length h is approximately h²κ/8.
/// Setting sag = tol/2: h = 2*sqrt(tol/κ).
///
/// The result is clamped to `[min_step, max_step]`.
pub(crate) fn curvature_based_step(
    curvature: f64,
    tolerance: f64,
    min_step: f64,
    max_step: f64,
) -> f64 {
    if curvature < 1e-12 {
        // Flat region — use maximum step
        return max_step;
    }

    // h = 2 * sqrt(tol / κ)
    let ideal = 2.0 * (tolerance / curvature).sqrt();
    ideal.clamp(min_step, max_step)
}

/// Compute the Jacobian condition number proxy for near-tangent detection.
///
/// Returns `|N1 × N2| / (|N1| * |N2|)` — the sine of the angle between
/// the surface normals. Values near zero indicate near-tangent configuration.
#[allow(dead_code)]
pub(crate) fn normal_cross_ratio(n1: &Vec3, n2: &Vec3) -> f64 {
    let cross_len = n1.cross(n2).length();
    let denom = n1.length() * n2.length();
    if denom < 1e-30 {
        return 0.0;
    }
    cross_len / denom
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
        let sum = estimate_intersection_curvature(&a, uv1.0, uv1.1, &b, uv2.0, uv2.1);
        assert!(k > 10.0, "curve curvature {k}");
        assert!(
            (sum - k).abs() <= 1e-9 * k,
            "the estimate takes the curve's: {sum} vs {k}"
        );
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
        let sum = estimate_intersection_curvature(&a, uv1.0, uv1.1, &b, uv2.0, uv2.1);
        assert!((sum - 1.5).abs() < 1e-9, "sum {sum}");
    }

    fn plane_with_normal(n: Vec3) -> SurfaceGeometry {
        let n = n.normalized().expect("normal");
        let u = Vec3::new(0.0, 1.0, 0.0).cross(&n).normalized().expect("u");
        SurfaceGeometry::Plane {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: n,
            u_axis: u,
            v_axis: n.cross(&u),
        }
    }

    /// Past the cap the ceiling is half the sag bound of the curve, its
    /// curvature the surfaces' over the sine of their angle: surfaces
    /// crossing square at a thousandfold radius allow √(tol/κ); a
    /// shallow crossing, the curve bending far more, allows less; and
    /// the cap holds where that is lower.
    #[test]
    fn the_sag_ceiling_reads_the_curve_curvature_over_the_crossing_sine() {
        let (tol, k, cap) = (1e-6, 1e-3, 0.016);
        let flat = plane_with_normal(Vec3::new(0.0, 0.0, 1.0));
        let square = plane_with_normal(Vec3::new(1.0, 0.0, 0.0));
        let shallow = plane_with_normal(Vec3::new(0.05, 0.0, 1.0));
        let at = |s| (s, (0.0, 0.0));
        let c_square = sag_step_ceiling(at(&flat), at(&square), k, tol, cap);
        assert!((c_square - (tol / k).sqrt()).abs() < 1e-12, "{c_square}");
        let c_shallow = sag_step_ceiling(at(&flat), at(&shallow), k, tol, cap);
        assert_eq!(c_shallow, cap, "a shallow crossing keeps the cap");
        assert_eq!(sag_step_ceiling(at(&flat), at(&square), 0.0, tol, cap), cap);
    }

    #[test]
    fn plane_has_zero_curvature() {
        let plane = SurfaceGeometry::Plane {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
            u_axis: Vec3::new(1.0, 0.0, 0.0),
            v_axis: Vec3::new(0.0, 1.0, 0.0),
        };
        let k = max_normal_curvature(&plane, 0.0, 0.0);
        assert!(k < 1e-10, "plane curvature should be zero, got {k}");
    }

    #[test]
    fn sphere_curvature_is_inverse_radius() {
        let sphere = SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, 0.0),
            radius: 2.0,
            axis: crate::geometry::Vec3::Z,
        };
        // At equator, away from poles
        let k = max_normal_curvature(&sphere, 0.5, std::f64::consts::FRAC_PI_2);
        // Principal curvature of a sphere is 1/r = 0.5
        assert!(
            (k - 0.5).abs() < 0.05,
            "sphere curvature expected ~0.5, got {k}"
        );
    }

    #[test]
    fn cylinder_curvature_is_inverse_radius() {
        let cyl = SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius: 1.0,
        };
        // Cylinder has κ1 = 1/r, κ2 = 0
        let k = max_normal_curvature(&cyl, 0.0, 0.0);
        assert!(
            (k - 1.0).abs() < 0.1,
            "cylinder curvature expected ~1.0, got {k}"
        );
    }

    #[test]
    fn flat_region_gives_max_step() {
        let step = curvature_based_step(0.0, 1e-6, 1e-6, 1e-3);
        assert!((step - 1e-3).abs() < 1e-10);
    }

    #[test]
    fn high_curvature_gives_small_step() {
        let step = curvature_based_step(100.0, 1e-6, 1e-8, 1e-3);
        // h = 2*sqrt(1e-6 / 100) = 2*sqrt(1e-8) = 2e-4
        assert!(step < 1e-3, "expected step < max, got {step}");
        assert!(step > 1e-8, "expected step > min, got {step}");
    }

    #[test]
    fn normal_cross_ratio_perpendicular() {
        let n1 = Vec3::new(1.0, 0.0, 0.0);
        let n2 = Vec3::new(0.0, 1.0, 0.0);
        let ratio = normal_cross_ratio(&n1, &n2);
        assert!((ratio - 1.0).abs() < 1e-10);
    }

    #[test]
    fn normal_cross_ratio_parallel() {
        let n1 = Vec3::new(0.0, 0.0, 1.0);
        let n2 = Vec3::new(0.0, 0.0, 1.0);
        let ratio = normal_cross_ratio(&n1, &n2);
        assert!(ratio < 1e-10);
    }
}
