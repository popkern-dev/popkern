//! Adaptive precision for geometric predicates.
//!
//! The foundational types ([`DoublePrecision`] and [`adaptive_sign`]) live in
//! `popkern_core::adaptive_precision` and are re-exported here for
//! backwards compatibility. This module adds `body_face_aabbs`, the
//! per-face boxes every point-in-solid query takes.

pub use popkern_core::adaptive_precision::{DoublePrecision, adaptive_sign};

use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::topology::{BRep, FaceHandle};

/// The per-face boxes the point-in-solid queries take
/// ([`crate::point_in_solid`] and [`crate::point_in_solid_final`]): every face with surface geometry, boxed as the
/// boolean's intersection stage boxes it (trim-scale where the surface
/// allows). Callers outside the boolean had no way to build them.
pub fn body_face_aabbs(brep: &BRep) -> Vec<(FaceHandle, Aabb)> {
    crate::intersect::compute_face_aabbs(brep)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adaptive_sign_clear() {
        assert_eq!(adaptive_sign(1.0, 1e-10), Some(std::cmp::Ordering::Greater));
        assert_eq!(adaptive_sign(-1.0, 1e-10), Some(std::cmp::Ordering::Less));
    }

    #[test]
    fn adaptive_sign_ambiguous() {
        assert_eq!(adaptive_sign(1e-15, 1e-10), None);
    }

    #[test]
    fn double_precision_add() {
        let a = DoublePrecision::from_f64(1.0);
        let b = DoublePrecision::from_f64(1e-16);
        let sum = a.dd_add(b);
        // Should preserve the small value that f64 would lose
        assert!((sum.to_f64() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn double_precision_mul() {
        let a = DoublePrecision::from_f64(3.0);
        let b = DoublePrecision::from_f64(7.0);
        let product = a.dd_mul(b);
        assert!((product.to_f64() - 21.0).abs() < 1e-14);
    }
}
