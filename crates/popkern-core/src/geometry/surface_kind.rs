//! What kind of surface a surface is, without its numbers.

use super::nurbs_surface::NurbsSurface;
use super::surface::SurfaceGeometry;
use serde::{Deserialize, Serialize};

/// The kind of a [`SurfaceGeometry`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum SurfaceKind {
    /// A plane.
    Plane,
    /// A round cylinder.
    Cylinder,
    /// A round cone.
    Cone,
    /// A sphere.
    Sphere,
    /// A torus.
    Torus,
    /// A NURBS surface.
    Nurbs,
    /// A Gregory patch.
    Gregory,
    /// A polyhedral spline patch.
    PolyhedralSpline,
}

impl SurfaceGeometry {
    /// The surface's kind.
    pub fn kind(&self) -> SurfaceKind {
        match self {
            Self::Plane { .. } => SurfaceKind::Plane,
            Self::Cylinder { .. } => SurfaceKind::Cylinder,
            Self::Cone { .. } => SurfaceKind::Cone,
            Self::Sphere { .. } => SurfaceKind::Sphere,
            Self::Torus { .. } => SurfaceKind::Torus,
            Self::Nurbs(_) => SurfaceKind::Nurbs,
            Self::Gregory(_) => SurfaceKind::Gregory,
            Self::PolyhedralSpline(_) => SurfaceKind::PolyhedralSpline,
        }
    }

    /// Whether the surface is drawn by control points: its feet are searched
    /// for, where a plane's or a round surface's are worked out.
    pub fn is_free_form(&self) -> bool {
        match self {
            Self::Nurbs(_) | Self::Gregory(_) | Self::PolyhedralSpline(_) => true,
            Self::Plane { .. }
            | Self::Cylinder { .. }
            | Self::Cone { .. }
            | Self::Sphere { .. }
            | Self::Torus { .. } => false,
        }
    }

    /// Whether the surface is flat: its chart is straight and has no end.
    pub fn is_plane(&self) -> bool {
        self.kind() == SurfaceKind::Plane
    }

    /// Whether the surface is a ring, closed both ways round.
    pub fn is_torus(&self) -> bool {
        self.kind() == SurfaceKind::Torus
    }

    /// The surface's net, where it is a NURBS surface.
    pub fn as_nurbs(&self) -> Option<&NurbsSurface> {
        match self {
            Self::Nurbs(n) => Some(n),
            Self::Plane { .. }
            | Self::Cylinder { .. }
            | Self::Cone { .. }
            | Self::Sphere { .. }
            | Self::Torus { .. }
            | Self::Gregory(_)
            | Self::PolyhedralSpline(_) => None,
        }
    }
}
