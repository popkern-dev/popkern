//! Scale-aware minimum padding for vertex-bounded parameter windows
//! (PK-462).
//!
//! `bounded_parameter_range` pads a face's projected uv box by half its
//! extent but at least 1.0, and the tight variant by 5% but at least
//! 0.05 — absolute uv lengths (along a cylinder's axis, across a
//! plane). On a millimetre-unit part, whose faces are a few thousandths
//! long, 1.0 is hundreds of times the part: intersection marches
//! traced the extended surfaces across that whole window, leaving the
//! real face and re-projecting at every step (an M6 bolt built 21x
//! slower than the same part at millimetre magnitudes). The floor now
//! scales with the face's own size below 0.5 and is unchanged above,
//! so every model at ordinary scale keeps its windows bit for bit.

use crate::geometry::Point3;
use crate::geometry::surface::SurfaceGeometry;

/// `floor` for each parameter of `surface`, scaled by the face's size
/// when that is below 0.5: the larger of the vertices' 3D extent and the
/// surface's own radius (a cap with one vertex still has its circle).
/// Degenerate sizes keep the unscaled floor.
///
/// The size and the 0.5 it stops scaling at are lengths, tuned at the
/// resolution of their day, so both read the tuned scale; a parameter
/// that is a length (a plane's u and v, a cylinder's or cone's v) is
/// padded by the floor in lengths, which scales with the resolution
/// too, and an angle or a knot value by the dimensionless floor. A scene
/// and the resolution scaled together keep their windows (a one-vertex
/// disc face, size 0, padded a part a thousandth the size by a whole
/// unit; fixed-resolution.md S2). At the tuned resolution every value
/// is PK-462's.
pub(crate) fn scaled_padding_floor(
    floor: f64,
    vertices: &[Point3],
    surface: &SurfaceGeometry,
) -> (f64, f64) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in vertices {
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    let extent = if vertices.is_empty() {
        0.0
    } else {
        ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2)).sqrt()
    };
    let radius = match surface {
        SurfaceGeometry::Cylinder { radius, .. } | SurfaceGeometry::Sphere { radius, .. } => {
            *radius
        }
        SurfaceGeometry::Torus {
            major_radius,
            minor_radius,
            ..
        } => major_radius + minor_radius,
        _ => 0.0,
    };
    let tuned = crate::tuned_scale();
    let size = extent.max(radius.abs());
    let share = if size.is_finite() && size > 0.0 {
        (2.0 * size / tuned).min(1.0)
    } else {
        1.0
    };
    let (u_length, v_length) = surface.parameters_are_lengths();
    let pad = |length: bool| floor * share * if length { tuned } else { 1.0 };
    (pad(u_length), pad(v_length))
}

/// `[lo - pad, hi + pad]`, each padded end stopped at a finite native
/// end unless the face reaches past it: a cone's chart below its apex row
/// is the mirrored nappe, where a solver window traced a plane's tangent
/// lines instead of on the face (generated corpus PC-K 313).
pub(crate) fn padded_within(lo: f64, hi: f64, pad: f64, (min, max): (f64, f64)) -> (f64, f64) {
    let a = if lo >= min {
        (lo - pad).max(min)
    } else {
        lo - pad
    };
    let b = if hi <= max {
        (hi + pad).min(max)
    } else {
        hi + pad
    };
    (a, b)
}

#[cfg(test)]
mod tests {
    use super::{padded_within, scaled_padding_floor};
    use crate::geometry::surface::SurfaceGeometry;
    use crate::geometry::{Point3, Vec3};

    fn cylinder(radius: f64) -> SurfaceGeometry {
        SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            radius,
        }
    }

    #[test]
    fn ordinary_scale_faces_keep_the_legacy_floor() {
        // The angle is padded by the floor, the length (v) by the floor
        // in lengths, which reads the tuned scale.
        let t = crate::tuned_scale();
        let v = [Point3::new(3.0, 0.0, 0.0), Point3::new(3.0, 0.0, 10.0)];
        assert_eq!(scaled_padding_floor(1.0, &v, &cylinder(3.0)), (1.0, t));
        assert_eq!(
            scaled_padding_floor(0.05, &v, &cylinder(3.0)),
            (0.05, 0.05 * t)
        );
        // A unit cube's faces are at the boundary: unchanged.
        let q = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
        assert_eq!(scaled_padding_floor(1.0, &q, &cylinder(0.0)), (1.0, t));
    }

    #[test]
    fn millimetre_scale_faces_get_a_proportional_floor() {
        let s = 1e-3 * crate::tuned_scale();
        let v = [
            Point3::new(3.0 * s, 0.0, 0.0),
            Point3::new(3.0 * s, 0.0, 10.0 * s),
        ];
        let floor = scaled_padding_floor(1.0, &v, &cylinder(3.0 * s)).1;
        let extent = (10.0f64 * s).hypot(0.0);
        assert!((floor - 2.0 * extent).abs() < 1e-18, "floor {floor}");
    }

    #[test]
    fn degenerate_faces_keep_the_legacy_floor() {
        let t = crate::tuned_scale();
        assert_eq!(scaled_padding_floor(1.0, &[], &cylinder(0.0)), (1.0, t));
    }

    #[test]
    fn padding_stops_at_a_finite_native_end_the_face_does_not_pass() {
        // A cone's v from its apex: the window's padding below the apex
        // row would reach the mirrored nappe.
        assert_eq!(
            padded_within(0.2, 1.0, 0.5, (0.0, f64::INFINITY)),
            (0.0, 1.5)
        );
        // An infinite end never stops it.
        assert_eq!(
            padded_within(0.2, 1.0, 0.5, (f64::NEG_INFINITY, f64::INFINITY)),
            (-0.3, 1.5)
        );
        // A face already past the end keeps its padding there.
        assert_eq!(
            padded_within(-0.1, 1.0, 0.5, (0.0, f64::INFINITY)),
            (-0.6, 1.5)
        );
    }
}
