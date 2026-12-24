//! A face's inner loop that bounds a disc of its own, parted out as a
//! face (PK-1129).
//!
//! A loop of one face sharing two or more vertices with the face's outer
//! loop, its corners paired as the face's interior meets them
//! (`pinch_corners`), is no hole: the two loops are the boundaries of
//! two discs touching at those vertices. A lens of another body cut
//! across a face from rim to rim, its ends on the rim, leaves the face
//! in two such pieces (scene 222: the keyhole splice joined the lens to
//! the rim at one end, the corner repair parted the merged loop at the
//! other, and the face held both pieces' boundaries, read as a disc
//! with a hole touching its rim at two points: non-manifold).
//!
//! [`BRep::part_face_at_loop`] moves the loop to a new face on the same
//! surface, sides and tolerance; the face's other holes go to the piece
//! holding them. Counts: F + 1, L unchanged (one hole fewer on the face,
//! one face more); V and E unchanged.

use crate::topology::{BRep, Face, FaceHandle, LoopHandle, VertexHandle};

use super::EulerError;

impl BRep {
    /// Move `inner`, an inner loop of `face` sharing at least two
    /// vertices with its outer loop, to a new face of its own on the same
    /// surface; returns the new face. The caller has paired the corners
    /// at the shared vertices (the loops part there as the faces'
    /// interiors meet them).
    ///
    /// # Errors
    ///
    /// [`EulerError::NotJoinable`] before anything changes when `inner`
    /// is not an inner loop of `face` or shares fewer than two vertices
    /// with the outer loop (a hole, or a keyhole one splice joins).
    pub fn part_face_at_loop(
        &mut self,
        face: FaceHandle,
        inner: LoopHandle,
    ) -> Result<FaceHandle, EulerError> {
        let decline = |reason: &str| EulerError::NotJoinable {
            face,
            reason: reason.into(),
        };
        let f = self.faces.get(face).ok_or(decline("no such face"))?;
        if !f.inner_loops.contains(&inner) {
            return Err(decline("the loop is not an inner loop of the face"));
        }
        let origins = |l: LoopHandle| -> Vec<VertexHandle> {
            self.loop_fins(l)
                .into_iter()
                .map(|h| self.half_edges[h].origin)
                .collect()
        };
        let outer = origins(f.outer_loop);
        let mut shared: Vec<VertexHandle> = origins(inner)
            .into_iter()
            .filter(|v| outer.contains(v))
            .collect();
        shared.sort();
        shared.dedup();
        if shared.len() < 2 {
            return Err(decline(
                "the loop shares fewer than two vertices with the outer loop",
            ));
        }
        let new_face = self.faces.insert(Face {
            outer_loop: inner,
            inner_loops: vec![],
            back: f.back,
            front: f.front,
            surface: f.surface.clone(),
            name: None,
            tolerance: f.tolerance,
            role: f.role,
        });
        self.faces.at(face).inner_loops.retain(|&l| l != inner);
        self.split_from(new_face, face);
        self.loops.at(inner).face = new_face;
        self.rehome_inner_loops_after_split(face, new_face);
        Ok(new_face)
    }
}

#[cfg(test)]
#[path = "pinch_face_part_tests.rs"]
mod tests;
