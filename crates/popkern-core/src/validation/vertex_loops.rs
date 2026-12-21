//! Vertex loops stand on their face's interior (PK-1116).
//!
//! A loop of no fins names the lone vertex it stands at. On a face with
//! edges (a vertex loop, not the first Euler step's empty face) the
//! vertex must lie on the face's surface within tolerance and strictly
//! inside its trim: a vertex loop off the face, on an edge, or in a hole
//! claims a contact that is not there.

use crate::error::ValidationError;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

impl BRep {
    /// Every loop of no fins that names no live vertex, and every vertex
    /// loop whose vertex lies off its face or not inside its trim.
    pub fn validate_vertex_loops_all(&self) -> Vec<ValidationError> {
        let mut errors = Vec::new();
        for (l, data) in &self.loops {
            if self.half_edges.contains_key(data.half_edge) {
                continue;
            }
            let finding = |reason: crate::error::VertexLoopRefusal| ValidationError::VertexLoop {
                loop_: l,
                face: data.face,
                reason,
            };
            let Some(vertex) = data.vertex.and_then(|v| self.vertices.get(v)) else {
                errors.push(finding(crate::error::VertexLoopRefusal::NoVertex));
                continue;
            };
            let Some(face) = self.faces.get(data.face) else {
                errors.push(finding(crate::error::VertexLoopRefusal::FaceGone));
                continue;
            };
            // The first Euler step's empty face has no trim to stand in.
            if face.outer_loop == l || face.surface.is_none() {
                continue;
            }
            let tolerance = Tolerance::default()
                .linear()
                .max(face.tolerance.unwrap_or(0.0))
                .max(vertex.tolerance.unwrap_or(0.0));
            if let Err(reason) = self.vertex_loop_site(data.face, &vertex.position, tolerance) {
                errors.push(finding(reason));
            }
        }
        errors
    }
}
