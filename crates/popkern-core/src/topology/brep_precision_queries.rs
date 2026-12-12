//! Identity queries and recovery operations for BRep precision tracking.
//!
//! Provides methods to check entity coincidence, imprecision overlap,
//! and to recover (tighten) entity tolerances.

use super::brep::BRep;
use crate::precision::EntityHandle;

impl BRep {
    /// List entities sorted by imprecision (worst first).
    ///
    /// Only entities with explicit (non-`None`) tolerance are included.
    pub fn degraded_entities(&self) -> Vec<(EntityHandle, f64)> {
        let mut result = Vec::new();
        for (vh, v) in &self.vertices {
            if let Some(tol) = v.tolerance {
                result.push((EntityHandle::Vertex(vh), tol));
            }
        }
        for (eh, e) in &self.edges {
            if let Some(tol) = e.tolerance {
                result.push((EntityHandle::Edge(eh), tol));
            }
        }
        for (fh, face) in &self.faces {
            if let Some(tol) = face.tolerance {
                result.push((EntityHandle::Face(fh), tol));
            }
        }
        result.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        result
    }
}

#[cfg(test)]
#[path = "brep_precision_queries_tests.rs"]
mod brep_precision_queries_tests;
