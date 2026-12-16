//! Every face has a surface. A face's geometry is its surface, as in
//! Parasolid and ACIS; an edge may lack a curve (a tolerant edge's
//! geometry is its faces' intersection), but a face may not lack its
//! surface (FD2 S2, decided with the user).

use crate::error::ValidationError;
use crate::topology::BRep;

impl BRep {
    /// One [`ValidationError::MissingSurface`] per face with no surface.
    pub fn validate_surface_presence_all(&self) -> Vec<ValidationError> {
        self.faces
            .iter()
            .filter(|(_, f)| f.surface.is_none())
            .map(|(face, _)| ValidationError::MissingSurface { face })
            .collect()
    }
}
