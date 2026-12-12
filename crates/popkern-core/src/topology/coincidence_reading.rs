//! The one reading of entity tolerances for coincidence (tolerant
//! modelling contract item 3; tolerant-modeling-foundations T6).
//!
//! Two entities are one place when their distance is within the sum of
//! their radii. An entity's radius is its own tolerance where that is
//! recorded past the linear reach (a curve end off its vertex, an imported
//! file's precision, a coarser operand's carried default), else half the
//! reach: within the resolution an entity is as placed as precise data,
//! and two precise entities are one place within the linear tolerance
//! (half each). Groups of more than two are decided whole by their
//! caller (the boolean's vertex table), since pairwise "within" is not
//! transitive.

use super::brep::BRep;
use crate::tolerance::Tolerance;
use crate::topology::VertexHandle;

impl Tolerance {
    /// The radius of precise data: half the linear reach, so two precise
    /// entities are one place within the linear tolerance.
    pub fn precise_radius(&self) -> f64 {
        0.5 * self.linear_reach()
    }

    /// An entity's own tolerance as it widens coincidence: `stamp` where
    /// it is recorded past the linear reach, else none (PK-1180: read as
    /// a radius at the linear tolerance, a vertex joined a hit 1.5e-6 up
    /// its edge where the same pair as precise operands stays two).
    pub fn own_tolerance(&self, stamp: Option<f64>) -> f64 {
        stamp.filter(|&t| t > self.linear_reach()).unwrap_or(0.0)
    }

    /// An entity's coincidence radius: its own tolerance, at least the
    /// precise radius.
    pub fn coincidence_radius(&self, stamp: Option<f64>) -> f64 {
        self.own_tolerance(stamp).max(self.precise_radius())
    }
}

impl BRep {
    /// Vertex `v`'s coincidence radius at this body's tolerance.
    pub fn vertex_coincidence_radius(&self, v: VertexHandle) -> f64 {
        self.tolerance
            .coincidence_radius(self.vertices.get(v).and_then(|x| x.tolerance))
    }

    /// Whether vertices `a` and `b` are one place: their distance within
    /// the sum of their coincidence radii (exact distance comparison).
    pub fn vertices_coincide(&self, a: VertexHandle, b: VertexHandle) -> bool {
        let (Some(pa), Some(pb)) = (self.vertices.get(a), self.vertices.get(b)) else {
            return false;
        };
        let reach = self.vertex_coincidence_radius(a) + self.vertex_coincidence_radius(b);
        crate::adaptive_precision::adaptive_dist_sq_lt(
            (pa.position.x, pa.position.y, pa.position.z),
            (pb.position.x, pb.position.y, pb.position.z),
            reach * reach,
        ) || pa.position.distance_to(&pb.position) <= reach
    }
}

#[cfg(test)]
#[path = "coincidence_reading_tests.rs"]
mod tests;
