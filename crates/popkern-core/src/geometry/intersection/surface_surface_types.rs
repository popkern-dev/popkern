//! Result types for surface-surface intersection (extracted from
//! `surface_surface.rs` under the file-size ratchet).

use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;
use serde::{Deserialize, Serialize};

/// A single intersection result between two surfaces.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum SurfaceSurfaceIntersection {
    /// The two surfaces intersect along a curve.
    Curve(Box<CurveOnSurface>),
    /// The two surfaces are coincident over a rectangular parameter region.
    CoincidentRegion {
        /// Parameter range in u for surface 1.
        u1_range: (f64, f64),
        /// Parameter range in v for surface 1.
        v1_range: (f64, f64),
        /// Parameter range in u for surface 2.
        u2_range: (f64, f64),
        /// Parameter range in v for surface 2.
        v2_range: (f64, f64),
    },
}

/// Result of a surface-surface intersection operation.
#[derive(Debug, Clone)]
pub struct SurfaceSurfaceIntersectionResult {
    /// All intersections found between the two surfaces.
    pub intersections: Vec<SurfaceSurfaceIntersection>,
}

impl SurfaceSurfaceIntersectionResult {
    /// The result with each curve that was not written down exactly proved
    /// to lie on both surfaces, where it can be
    /// ([`CurveOnSurface::certified`]).
    pub(crate) fn proved(
        self,
        surfaces: (&SurfaceGeometry, &SurfaceGeometry),
        tolerance: &Tolerance,
    ) -> Self {
        self.each_curve(|c| c.certified(surfaces, tolerance))
    }

    /// The result with each curve's account completed against the pair
    /// ([`CurveOnSurface::placed`]).
    pub(crate) fn placed(
        self,
        surfaces: (&SurfaceGeometry, &SurfaceGeometry),
        tolerance: &Tolerance,
    ) -> Self {
        self.each_curve(|c| c.placed(surfaces, tolerance))
    }

    fn each_curve(self, change: impl Fn(CurveOnSurface) -> CurveOnSurface) -> Self {
        let one = |i| match i {
            SurfaceSurfaceIntersection::Curve(c) => {
                SurfaceSurfaceIntersection::Curve(Box::new(change(*c)))
            }
            region @ SurfaceSurfaceIntersection::CoincidentRegion { .. } => region,
        };
        Self {
            intersections: self.intersections.into_iter().map(one).collect(),
        }
    }
}
