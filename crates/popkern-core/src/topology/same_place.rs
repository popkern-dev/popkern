//! Whether two faces are one place over the area both cover: the question
//! of [`crate::geometry::same_place`] put to two faces.

use crate::geometry::Point3;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::same_place::{Area, Placed, one_surface, surfaces_lie};
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::uv_projection::bounded_parameter_range;
use crate::topology::{BRep, FaceHandle};
use crate::validation::FaceUvContainment;

/// Points each boundary edge is read at.
const STATIONS_PER_EDGE: usize = 5;

/// A face as the question reads it: its surface, its boundary's points, the
/// window of its chart and its box, read once for every face it is asked of.
pub struct FaceArea<'a> {
    brep: &'a BRep,
    face: FaceHandle,
    surface: &'a SurfaceGeometry,
    boundary: Vec<Point3>,
    window: ((f64, f64), (f64, f64)),
    reach_box: Aabb,
}

impl<'a> FaceArea<'a> {
    /// `face` of `brep`; `None` without a surface or a boundary.
    pub fn of(brep: &'a BRep, face: FaceHandle) -> Option<Self> {
        Self::boxed(brep, face, brep.face_extent_box(face)?)
    }

    /// [`Self::of`] for a caller that has the face's box.
    pub fn boxed(brep: &'a BRep, face: FaceHandle, reach_box: Aabb) -> Option<Self> {
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let boundary = brep.face_outer_loop_sample_positions(face, STATIONS_PER_EDGE);
        if boundary.is_empty() {
            return None;
        }
        let window = bounded_parameter_range(&boundary, surface);
        Some(Self {
            brep,
            face,
            surface,
            boundary,
            window,
            reach_box,
        })
    }

    /// The face.
    pub fn face(&self) -> FaceHandle {
        self.face
    }

    /// How this face and `other` lie over the area both cover, `reach`
    /// being the distance within which two places are one.
    pub fn lies_with(&self, other: &FaceArea<'_>, reach: f64) -> Placed {
        let (ours, theirs) = (|uv| self.covers(uv), |uv| other.covers(uv));
        surfaces_lie(&self.area(&ours), &other.area(&theirs), reach)
    }

    /// How this face and `other` lie over the whole of both: whether one
    /// surface carries the two.
    pub fn continues(&self, other: &FaceArea<'_>, reach: f64) -> Placed {
        let (ours, theirs) = (|uv| self.covers(uv), |uv| other.covers(uv));
        one_surface(&self.area(&ours), &other.area(&theirs), reach)
    }

    fn area<'b>(&'b self, covers: &'b dyn Fn((f64, f64)) -> bool) -> Area<'b> {
        Area {
            surface: self.surface,
            window: self.window,
            reach_box: self.reach_box.clone(),
            boundary: self.boundary.clone(),
            covers,
        }
    }

    /// A trim that can't be read covers nothing: the point is no evidence.
    fn covers(&self, (u, v): (f64, f64)) -> bool {
        self.brep
            .face_uv_trim_containment(self.face, self.surface, u, v)
            .is_some_and(|c| c != FaceUvContainment::Outside)
    }
}
