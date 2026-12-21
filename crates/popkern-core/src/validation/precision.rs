//! Precision validation checks for BRep models.
//!
//! Two entry points:
//! - [`BRep::validate_precision_fast`] — returns on first error (used by `validate()`).
//! - [`BRep::validate_precision_thorough`] — collects all errors (used by `validate_all()`).
//!
//! Current checks:
//! 1. **Bounds check:** entity tolerance must be in `[numerical_floor, max_imprecision]`.
//! 2. **The tolerance ordering** (contract item 1): no edge's tolerance
//!    exceeds an end vertex's (vertex >= edge; the old vertex <= edge test
//!    is retired, tolerant-modeling-foundations T3).

use crate::error::ValidationError;
use crate::precision::{
    DiagnosticSeverity, EntityHandle, PrecisionDiagnostic, PrecisionDiagnosticKind, Remediation,
};
use crate::tolerance::Tolerance;
use crate::topology::BRep;

impl BRep {
    /// Fast precision validation — returns on first error.
    ///
    /// Checks all entities with explicit tolerances against the BRep's
    /// `max_imprecision` upper bound and `tolerance.numerical_floor()` lower
    /// bound.
    ///
    /// This is a no-op on models where all entity tolerances are `None`.
    pub fn validate_precision_fast(&self) -> Result<(), ValidationError> {
        let floor = Tolerance::default().numerical_floor();
        let max = self.max_imprecision;

        // --- Bounds checks on vertices ---
        for (vh, v) in &self.vertices {
            if let Some(tol) = v.tolerance {
                self.check_bounds(tol, max, floor, EntityHandle::Vertex(vh))?;
            }
        }

        // --- Bounds checks on edges ---
        for (eh, e) in &self.edges {
            if let Some(tol) = e.tolerance {
                self.check_bounds(tol, max, floor, EntityHandle::Edge(eh))?;
            }
        }

        // --- Bounds checks on faces ---
        for (fh, f) in &self.faces {
            if let Some(tol) = f.tolerance {
                self.check_bounds(tol, max, floor, EntityHandle::Face(fh))?;
            }
        }

        // The tolerance ordering (contract item 1: a vertex's ball holds
        // its edges' tubes, vertex >= edge; tolerant-modeling-foundations
        // T3). The closure checks read each edge end against its ball.
        if let Some(e) = self.ordering_violations().next() {
            return Err(e);
        }
        Ok(())
    }

    /// Thorough precision validation — collects all errors without returning early.
    ///
    /// Runs the same checks as [`validate_precision_fast`] but accumulates
    /// every violation into the returned `Vec` instead of short-circuiting.
    pub fn validate_precision_thorough(&self) -> Vec<ValidationError> {
        let mut errors = Vec::new();
        let floor = Tolerance::default().numerical_floor();
        let max = self.max_imprecision;

        // --- Bounds checks on vertices ---
        for (vh, v) in &self.vertices {
            if let Some(tol) = v.tolerance
                && let Err(e) = self.check_bounds(tol, max, floor, EntityHandle::Vertex(vh))
            {
                errors.push(e);
            }
        }

        // --- Bounds checks on edges ---
        for (eh, e) in &self.edges {
            if let Some(tol) = e.tolerance
                && let Err(e) = self.check_bounds(tol, max, floor, EntityHandle::Edge(eh))
            {
                errors.push(e);
            }
        }

        // --- Bounds checks on faces ---
        for (fh, f) in &self.faces {
            if let Some(tol) = f.tolerance
                && let Err(e) = self.check_bounds(tol, max, floor, EntityHandle::Face(fh))
            {
                errors.push(e);
            }
        }

        // The ordering: see `validate_precision_fast`.
        errors.extend(self.ordering_violations());
        errors
    }

    /// Every edge whose tolerance exceeds an end vertex's (contract item
    /// 1's ordering part: vertex >= edge), up to the rounding allowance.
    fn ordering_violations(&self) -> impl Iterator<Item = ValidationError> + '_ {
        self.edges.iter().flat_map(move |(eh, edge)| {
            let t_e = self.edge_tolerance(eh);
            let ends = self.half_edges.get(edge.half_edge).map(|he| {
                [
                    Some(he.origin),
                    he.mate()
                        .and_then(|m| self.half_edges.get(m))
                        .map(|m| m.origin),
                ]
            });
            ends.into_iter()
                .flatten()
                .flatten()
                .filter(move |&v| {
                    t_e > self.vertex_tolerance(v) * (1.0 + crate::tolerance::LINEAR_ROUNDING)
                })
                .map(move |v| ValidationError::Precision {
                    diagnostic: PrecisionDiagnostic {
                        severity: DiagnosticSeverity::Error,
                        kind: PrecisionDiagnosticKind::ContainmentViolation,
                        entities: vec![EntityHandle::Edge(eh), EntityHandle::Vertex(v)],
                        measured: t_e,
                        threshold: self.vertex_tolerance(v),
                        remediation: Remediation::RecoverVertexPrecision(v),
                    },
                })
        })
    }

    /// Check that `tol` is within `[floor, max]`, returning the appropriate
    /// `ValidationError::Precision` on violation.
    fn check_bounds(
        &self,
        tol: f64,
        max: f64,
        floor: f64,
        entity: EntityHandle,
    ) -> Result<(), ValidationError> {
        if tol > max {
            return Err(ValidationError::Precision {
                diagnostic: PrecisionDiagnostic {
                    severity: DiagnosticSeverity::Error,
                    kind: PrecisionDiagnosticKind::ExceedsMaxBound,
                    entities: vec![entity],
                    measured: tol,
                    threshold: max,
                    remediation: match entity {
                        EntityHandle::Vertex(vh) => Remediation::RecoverVertexPrecision(vh),
                        EntityHandle::Edge(eh) => Remediation::RecoverEdgePrecision(eh),
                        EntityHandle::Face(_) => Remediation::Manual("re-fit face surface".into()),
                    },
                },
            });
        }
        if tol < floor {
            return Err(ValidationError::Precision {
                diagnostic: PrecisionDiagnostic {
                    severity: DiagnosticSeverity::Error,
                    kind: PrecisionDiagnosticKind::BelowNumericalFloor,
                    entities: vec![entity],
                    measured: tol,
                    threshold: floor,
                    remediation: Remediation::Manual(format!(
                        "tolerance {tol} is below numerical floor {floor}; \
                         set to at least {floor}"
                    )),
                },
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::geometry::Point3;
    use crate::precision::{DiagnosticSeverity, PrecisionDiagnosticKind};
    use crate::tolerance::Tolerance;
    use crate::topology::BRep;

    /// Helper: build a minimal BRep with one edge (two vertices, two half-edges).
    fn brep_with_one_edge() -> BRep {
        let mut brep = BRep::new();
        let mvfs = brep.mvfs(Point3::new(0.0, 0.0, 0.0)).unwrap();
        let _mev = brep
            .mev_at_vertex(mvfs.vertex, mvfs.loop_, Point3::new(1.0, 0.0, 0.0))
            .unwrap();
        brep
    }

    // -----------------------------------------------------------------------
    // No-op on clean models
    // -----------------------------------------------------------------------

    #[test]
    fn clean_model_passes_fast() {
        let brep = brep_with_one_edge();
        assert!(brep.validate_precision_fast().is_ok());
    }

    #[test]
    fn clean_model_passes_thorough() {
        let brep = brep_with_one_edge();
        assert!(brep.validate_precision_thorough().is_empty());
    }

    #[test]
    fn unit_cube_passes_precision() {
        let cube = BRep::unit_cube().unwrap();
        assert!(cube.validate_precision_fast().is_ok());
        assert!(cube.validate_precision_thorough().is_empty());
    }

    // -----------------------------------------------------------------------
    // ExceedsMaxBound
    // -----------------------------------------------------------------------

    #[test]
    fn vertex_exceeds_max_bound_fast() {
        let mut brep = brep_with_one_edge();
        let vh = brep.vertices.keys().next().unwrap();
        brep.vertices[vh].tolerance = Some(brep.max_imprecision + 1.0);

        let err = brep.validate_precision_fast().unwrap_err();
        if let crate::error::ValidationError::Precision { diagnostic } = &err {
            assert_eq!(diagnostic.severity, DiagnosticSeverity::Error);
            assert!(matches!(
                diagnostic.kind,
                PrecisionDiagnosticKind::ExceedsMaxBound
            ));
        } else {
            panic!("expected Precision error, got: {err:?}");
        }
    }

    #[test]
    fn edge_exceeds_max_bound_thorough() {
        let mut brep = brep_with_one_edge();
        let eh = brep.edges.keys().next().unwrap();
        brep.edges[eh].tolerance = Some(brep.max_imprecision + 1.0);

        let errors = brep.validate_precision_thorough();
        assert!(!errors.is_empty());
        assert!(errors.iter().any(|e| matches!(
            e,
            crate::error::ValidationError::Precision {
                diagnostic
            } if matches!(diagnostic.kind, PrecisionDiagnosticKind::ExceedsMaxBound)
        )));
    }

    #[test]
    fn face_exceeds_max_bound() {
        let mut brep = brep_with_one_edge();
        let fh = brep.faces.keys().next().unwrap();
        brep.faces[fh].tolerance = Some(brep.max_imprecision + 1.0);

        let err = brep.validate_precision_fast().unwrap_err();
        if let crate::error::ValidationError::Precision { diagnostic } = &err {
            assert!(matches!(
                diagnostic.kind,
                PrecisionDiagnosticKind::ExceedsMaxBound
            ));
        } else {
            panic!("expected Precision error");
        }
    }

    // -----------------------------------------------------------------------
    // BelowNumericalFloor
    // -----------------------------------------------------------------------

    #[test]
    fn vertex_below_floor_fast() {
        let mut brep = brep_with_one_edge();
        let vh = brep.vertices.keys().next().unwrap();
        let floor = Tolerance::default().numerical_floor();
        brep.vertices[vh].tolerance = Some(floor * 0.1);

        let err = brep.validate_precision_fast().unwrap_err();
        if let crate::error::ValidationError::Precision { diagnostic } = &err {
            assert!(matches!(
                diagnostic.kind,
                PrecisionDiagnosticKind::BelowNumericalFloor
            ));
        } else {
            panic!("expected Precision error");
        }
    }

    #[test]
    fn edge_below_floor_thorough() {
        let mut brep = brep_with_one_edge();
        let eh = brep.edges.keys().next().unwrap();
        let floor = Tolerance::default().numerical_floor();
        brep.edges[eh].tolerance = Some(floor * 0.01);

        let errors = brep.validate_precision_thorough();
        assert!(errors.iter().any(|e| matches!(
            e,
            crate::error::ValidationError::Precision {
                diagnostic
            } if matches!(diagnostic.kind, PrecisionDiagnosticKind::BelowNumericalFloor)
        )));
    }

    // -----------------------------------------------------------------------
    // ContainmentViolation
    // -----------------------------------------------------------------------

    #[test]
    fn an_edge_wider_than_its_vertices_breaks_the_order() {
        // Failing state: the relaxed check (T1) passed it.
        let mut brep = brep_with_one_edge();
        let eh = brep.edges.keys().next().unwrap();
        brep.edges[eh].tolerance = Some(Tolerance::default().linear() * 3.0);
        let err = brep.validate_precision_fast().unwrap_err();
        assert!(matches!(
            err,
            crate::error::ValidationError::Precision { ref diagnostic }
                if matches!(diagnostic.kind, PrecisionDiagnosticKind::ContainmentViolation)
        ));
        assert_eq!(brep.validate_precision_thorough().len(), 2, "both ends");
        brep.measure_and_settle();
        assert!(brep.validate_precision_fast().is_ok(), "settled");
    }

    #[test]
    fn a_vertex_wider_than_its_edge_is_the_contracts_order() {
        // The retired vertex <= edge test flagged this; under the
        // contract a vertex's ball holds its edges' tubes.
        let mut brep = brep_with_one_edge();
        let eh = brep.edges.keys().next().unwrap();
        brep.edges[eh].tolerance = Some(Tolerance::default().linear() * 2.0);
        let wide = Tolerance::default().linear() * 3.0;
        for (_, v) in brep.vertices.iter_mut() {
            v.tolerance = Some(wide);
        }
        assert!(brep.validate_precision_fast().is_ok());
        assert!(brep.validate_precision_thorough().is_empty());
    }

    // -----------------------------------------------------------------------
    // No false positive: valid explicit tolerances
    // -----------------------------------------------------------------------

    #[test]
    fn valid_explicit_tolerances_pass() {
        let mut brep = brep_with_one_edge();
        let floor = Tolerance::default().numerical_floor();
        let max = brep.max_imprecision;
        let safe = (floor + max) / 2.0;

        // Set all entity tolerances to a safe mid-range value.
        for (_, v) in brep.vertices.iter_mut() {
            v.tolerance = Some(safe);
        }
        for (_, e) in brep.edges.iter_mut() {
            // Edge tolerance must be >= vertex tolerance for containment.
            e.tolerance = Some(safe);
        }
        for (_, f) in brep.faces.iter_mut() {
            f.tolerance = Some(safe);
        }

        assert!(brep.validate_precision_fast().is_ok());
        assert!(brep.validate_precision_thorough().is_empty());
    }

    // -----------------------------------------------------------------------
    // Multiple errors collected by thorough
    // -----------------------------------------------------------------------

    #[test]
    fn thorough_collects_multiple_error_types() {
        let mut brep = brep_with_one_edge();
        let floor = Tolerance::default().numerical_floor();

        // One vertex below floor, one face above max.
        let vh = brep.vertices.keys().next().unwrap();
        brep.vertices[vh].tolerance = Some(floor * 0.01);

        let fh = brep.faces.keys().next().unwrap();
        brep.faces[fh].tolerance = Some(brep.max_imprecision + 10.0);

        let errors = brep.validate_precision_thorough();
        assert!(
            errors.len() >= 2,
            "expected >= 2 errors, got {}",
            errors.len()
        );
    }
}
