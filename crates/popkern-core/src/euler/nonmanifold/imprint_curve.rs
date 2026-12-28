//! A curve lying on a face made an edge of it, wherever its ends stand.
//!
//! [`BRep::imprint_edge`] joins two vertices the face already has. Here the
//! curve comes first: an end at a vertex of the face takes it, one on a
//! boundary edge splits it there, and one inside the face gets a vertex of
//! its own.

use super::{EulerError, TouchGlue};
use crate::geometry::Point3;
use crate::geometry::curve::{CurveEval, CurveOnEdge};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

/// Where along a curve the face holding it is read: no construction puts a
/// vertex there.
const READ_AT: f64 = 0.381_966;

/// What [`BRep::imprint_curve`] made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ImprintedCurve {
    /// The edge along the curve.
    pub edge: EdgeHandle,
    /// The face it was made across.
    pub face: FaceHandle,
    /// The face split off, when the edge parted it.
    pub new_face: Option<FaceHandle>,
}

impl BRep {
    /// Make `curve`, which lies on one surface with `faces`, an edge of the
    /// one of them it runs across. Its ends must be two places, and it must
    /// cross no edge between them. `None` where it runs along an edge the
    /// faces already have. On an error the body is unchanged.
    ///
    /// # Errors
    ///
    /// [`EulerError::OffTheFaces`] when none of `faces` holds the curve, and
    /// an edge split's, a vertex loop's or the imprint's own decline.
    pub fn imprint_curve(
        &mut self,
        faces: &[FaceHandle],
        curve: &CurveOnEdge,
    ) -> Result<Option<ImprintedCurve>, EulerError> {
        let reach = Tolerance::default().linear_reach();
        let at = |t: f64| curve.geometry.point_at(t);
        let read = at(curve.t_start + READ_AT * (curve.t_end - curve.t_start));
        let mut edges = faces.iter().flat_map(|&f| self.face_edges(f));
        if edges.any(|e| self.edge_interior_holds(e, &read, reach)) {
            return Ok(None);
        }
        let Some(&face) = faces
            .iter()
            .find(|&&f| self.face_interior_holds(f, &read, reach))
        else {
            return Err(EulerError::OffTheFaces { at: read });
        };
        let mut work = self.clone();
        let v0 = work.vertex_on_face(face, at(curve.t_start))?;
        let v1 = work.vertex_on_face(face, at(curve.t_end))?;
        let made = work.imprint_edge(face, v0, v1, curve.clone())?;
        *self = work;
        Ok(Some(ImprintedCurve {
            edge: made.edge,
            face,
            new_face: made.new_face,
        }))
    }

    /// `face`'s vertex at `p`, made there where it has none.
    fn vertex_on_face(&mut self, face: FaceHandle, p: Point3) -> Result<VertexHandle, EulerError> {
        // As far as a curve's end may stand from the boundary it ends on.
        let near = 2.0 * Tolerance::default().linear_reach();
        let on_boundary = (self.face_vertices(face).into_iter())
            .any(|v| self.vertices[v].position.distance_to(&p) <= near)
            || (self.face_edges(face).into_iter()).any(|e| self.edge_interior_holds(e, &p, near));
        if on_boundary {
            return self.vertex_at_curve_end(face, p, near, &mut TouchGlue::default());
        }
        Ok(self.make_vertex_loop(face, p)?.vertex)
    }
}

#[cfg(test)]
#[path = "imprint_curve_tests.rs"]
mod tests;
