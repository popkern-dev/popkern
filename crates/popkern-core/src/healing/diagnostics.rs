//! Diagnostic types for healing analysis and repair.
//!
//! A [`DefectRecord`] is one typed finding ([`Defect`], the vocabulary
//! validation and healing share, `validation::report`) with where it is
//! and the remedy for its kind; its category, severity, entities,
//! measurements and description are read from the finding (FD2 S2:
//! healing reads validation's defects, never a description of them).

use std::fmt;

use serde::{Deserialize, Serialize};

use crate::error::ValidationError;
use crate::geometry::Point3;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::topology::{EdgeHandle, FaceHandle, VertexHandle};
pub use crate::validation::report::{
    Defect, DefectCategory, EntityRef, KnotSite, QualityDefect, QualityMeasure, Severity,
    SmallFaceKind,
};

/// Geometric location of a defect — for UI camera positioning and highlighting.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum DefectLocation {
    /// A specific 3D point.
    Point(Point3),
    /// A point in surface parameter space.
    ParameterPoint {
        /// U parameter.
        u: f64,
        /// V parameter.
        v: f64,
    },
    /// A region in surface parameter space.
    ParameterRegion {
        /// U parameter range.
        u_range: (f64, f64),
        /// V parameter range.
        v_range: (f64, f64),
    },
    /// A 3D bounding box enclosing the defect region.
    BoundingBox(Aabb),
}

/// Suggested repair action for a defect.
///
/// Mirrors popkern-bool's `Remediation` pattern. The UI can present
/// these as one-click repair options.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Remediation {
    /// What action to take.
    pub action: RemediationAction,
    /// Suggested new value, if applicable.
    pub value: Option<f64>,
}

impl Remediation {
    /// The action alone.
    pub fn of(action: RemediationAction) -> Self {
        Self {
            action,
            value: None,
        }
    }

    /// Why the action might help, for display.
    pub fn rationale(&self) -> &'static str {
        self.action.rationale()
    }
}

/// Possible remediation actions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RemediationAction {
    /// Widen tolerance to absorb the defect.
    AbsorbTolerance,
    /// Move geometry to close a gap or fix inconsistency.
    AdjustGeometry,
    /// Remove a degenerate entity.
    RemoveEntity,
    /// Split an entity at a defect location.
    SplitEntity,
    /// Replace a NURBS surface with an exact analytical form.
    SimplifySurface,
    /// Fix the vertex >= edge tolerance ordering.
    EnforceToleranceHierarchy,
    /// Reconstruct missing periodic-surface closure topology.
    RestorePeriodicTopology,
    /// Reconstruct missing singularity topology at poles.
    RestoreSingularityTopology,
    /// Re-derive edge curve from adjacent surfaces.
    RecomputeEdgeCurve,
    /// Reparameterize a surface to reduce UV distortion.
    ReparameterizeSurface,
    /// Recompute a half-edge's parameter curve from 3D geometry.
    RecomputePCurve,
}

impl RemediationAction {
    /// Why the action might help, for display.
    pub fn rationale(self) -> &'static str {
        match self {
            Self::AbsorbTolerance => "Widen the tolerance to absorb the gap",
            Self::AdjustGeometry => "Move the geometry to remove the inconsistency",
            Self::RemoveEntity => "Remove the degenerate entity",
            Self::SplitEntity => "Split the entity where the defect lies",
            Self::SimplifySurface => "Replace the surface with its exact analytic form",
            Self::EnforceToleranceHierarchy => {
                "A vertex's tolerance covers its edges' (vertex >= edge)"
            }
            Self::RestorePeriodicTopology => "Reconstruct the missing seam edge",
            Self::RestoreSingularityTopology => {
                "Reconstruct the degenerate edge at the surface singularity"
            }
            Self::RecomputeEdgeCurve => "Re-derive the edge curve from its adjacent surfaces",
            Self::ReparameterizeSurface => "Reparameterize the surface to remove the distortion",
            Self::RecomputePCurve => "Recompute the pcurve from the edge curve on the surface",
        }
    }
}

/// The remedy for a defect's kind: one table, so a kind has one remedy.
pub fn remediation_for(defect: &Defect) -> Option<Remediation> {
    use QualityDefect as Q;
    use RemediationAction as A;
    let action = match defect {
        Defect::Invalid(e) => match e {
            ValidationError::CurveSurfaceDeviation { .. } => A::RecomputeEdgeCurve,
            ValidationError::PcurveDeviation { .. } => A::RecomputePCurve,
            ValidationError::SelfIntersection { .. } => A::SplitEntity,
            ValidationError::InconsistentOrientation { .. } => A::AdjustGeometry,
            ValidationError::Precision { .. } => A::EnforceToleranceHierarchy,
            _ => return None,
        },
        Defect::Quality(q) => match q {
            Q::ShortEdge { .. } | Q::SmallFace { .. } | Q::SingularityEdge { .. } => {
                A::RemoveEntity
            }
            Q::MissingCurve { .. } => A::RecomputeEdgeCurve,
            Q::DegenerateParameterPoint { .. }
            | Q::ParameterDistortion { .. }
            | Q::SelfOverlappingParameterization { .. } => A::ReparameterizeSurface,
            Q::PcurveOutsideDomain { .. } => A::RecomputePCurve,
            Q::MissingSeam { .. } => A::RestorePeriodicTopology,
            Q::MissingSingularityEdge { .. } => A::RestoreSingularityTopology,
            Q::NearOrigin { .. } => A::AdjustGeometry,
            Q::KnotDiscontinuity {
                multiplicity,
                degree,
                ..
            } if multiplicity >= degree => A::AdjustGeometry,
            _ => return None,
        },
    };
    Some(Remediation::of(action))
}

/// A single detected defect with full diagnostic context: the typed
/// finding, where it is, and its remedy.
#[derive(Debug, Clone)]
pub struct DefectRecord {
    /// The finding.
    pub defect: Defect,
    /// Geometric location — for camera positioning.
    pub location: Option<DefectLocation>,
    /// Suggested repair action.
    pub remediation: Option<Remediation>,
}

impl DefectRecord {
    /// A record of `defect` with the remedy for its kind.
    pub fn new(defect: impl Into<Defect>) -> Self {
        let defect = defect.into();
        let remediation = remediation_for(&defect);
        Self {
            defect,
            location: None,
            remediation,
        }
    }

    /// Defect category (topological, geometric, etc.).
    pub fn category(&self) -> DefectCategory {
        self.defect.category()
    }

    /// How severe the defect is.
    pub fn severity(&self) -> Severity {
        self.defect.severity()
    }

    /// Human-readable description, rendered from the finding.
    pub fn description(&self) -> String {
        self.defect.to_string()
    }

    /// Affected entities — for selection highlighting.
    pub fn entities(&self) -> Vec<EntityRef> {
        self.defect.entities()
    }

    /// The measured value that triggered the defect.
    pub fn measured_value(&self) -> Option<f64> {
        self.defect.measured_value()
    }

    /// The threshold that was exceeded.
    pub fn threshold(&self) -> Option<f64> {
        self.defect.threshold()
    }
}

impl fmt::Display for DefectRecord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "[{}] {}: {}",
            self.severity(),
            self.category(),
            self.defect
        )?;
        if let (Some(measured), Some(threshold)) = (self.measured_value(), self.threshold()) {
            write!(f, " (measured: {measured:.6}, threshold: {threshold:.6})")?;
        }
        Ok(())
    }
}

/// Summary statistics for a healing report.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct HealingSummary {
    /// Total number of defects.
    pub total: usize,
    /// Number of critical defects.
    pub critical: usize,
    /// Number of error defects.
    pub error: usize,
    /// Number of warning defects.
    pub warning: usize,
    /// Number of informational defects.
    pub info: usize,
}

/// Aggregate analysis report with filtering and summary methods.
///
/// Collects all defects found during analysis. Provides filtering
/// by severity, category, and entity for UI presentation.
#[derive(Debug, Clone, Default)]
pub struct HealingReport {
    defects: Vec<DefectRecord>,
}

impl HealingReport {
    /// Create an empty report.
    pub fn new() -> Self {
        Self {
            defects: Vec::new(),
        }
    }

    /// Add a defect to the report.
    pub fn push(&mut self, defect: DefectRecord) {
        self.defects.push(defect);
    }

    /// Number of defects in the report.
    pub fn len(&self) -> usize {
        self.defects.len()
    }

    /// Returns true if no defects were found.
    pub fn is_empty(&self) -> bool {
        self.defects.is_empty()
    }

    /// Returns true if no defects of Warning severity or above were found.
    pub fn is_clean(&self) -> bool {
        !self
            .defects
            .iter()
            .any(|d| d.severity() >= Severity::Warning)
    }

    /// Returns the highest severity found, or `None` if the report is empty.
    pub fn worst_severity(&self) -> Option<Severity> {
        self.defects.iter().map(DefectRecord::severity).max()
    }

    /// Iterate over all defects.
    pub fn iter(&self) -> impl Iterator<Item = &DefectRecord> {
        self.defects.iter()
    }

    /// Filter defects by severity level (returns those at or above the given level).
    pub fn by_severity(&self, min_severity: Severity) -> Vec<&DefectRecord> {
        self.defects
            .iter()
            .filter(|d| d.severity() >= min_severity)
            .collect()
    }

    /// Filter defects by category.
    pub fn by_category(&self, category: DefectCategory) -> Vec<&DefectRecord> {
        self.defects
            .iter()
            .filter(|d| d.category() == category)
            .collect()
    }

    /// Defects that name `handle`.
    pub fn for_vertex(&self, handle: VertexHandle) -> Vec<&DefectRecord> {
        self.naming(|e| matches!(e, EntityRef::Vertex(h) if *h == handle))
    }

    /// Defects that name `handle` (alone, in a pair, or on a face).
    pub fn for_edge(&self, handle: EdgeHandle) -> Vec<&DefectRecord> {
        self.naming(|e| match e {
            EntityRef::Edge(h) | EntityRef::EdgeOnFace(h, _) => *h == handle,
            EntityRef::EdgePair(a, b) => *a == handle || *b == handle,
            _ => false,
        })
    }

    /// Defects that name `handle` (alone, in a pair, or under an edge).
    pub fn for_face(&self, handle: FaceHandle) -> Vec<&DefectRecord> {
        self.naming(|e| match e {
            EntityRef::Face(h) | EntityRef::EdgeOnFace(_, h) => *h == handle,
            EntityRef::FacePair(a, b) => *a == handle || *b == handle,
            _ => false,
        })
    }

    fn naming(&self, names: impl Fn(&EntityRef) -> bool) -> Vec<&DefectRecord> {
        self.defects
            .iter()
            .filter(|d| d.entities().iter().any(&names))
            .collect()
    }

    /// Summary counts by severity.
    pub fn summary(&self) -> HealingSummary {
        let mut s = HealingSummary {
            total: self.defects.len(),
            ..HealingSummary::default()
        };
        for d in &self.defects {
            match d.severity() {
                Severity::Critical => s.critical += 1,
                Severity::Error => s.error += 1,
                Severity::Warning => s.warning += 1,
                Severity::Info => s.info += 1,
            }
        }
        s
    }

    /// Consume the report and return the defect vector.
    pub fn into_defects(self) -> Vec<DefectRecord> {
        self.defects
    }

    /// Access the defect slice.
    pub fn defects(&self) -> &[DefectRecord] {
        &self.defects
    }
}

/// A detector's findings become records with their remedies.
impl<D: Into<Defect>> Extend<D> for HealingReport {
    fn extend<I: IntoIterator<Item = D>>(&mut self, iter: I) {
        self.defects.extend(iter.into_iter().map(DefectRecord::new));
    }
}

impl fmt::Display for HealingReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = self.summary();
        write!(
            f,
            "Healing report: {} defects ({} critical, {} error, {} warning, {} info)",
            s.total, s.critical, s.error, s.warning, s.info
        )
    }
}

#[cfg(test)]
#[path = "diagnostics_tests.rs"]
mod diagnostics_tests;
