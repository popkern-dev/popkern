//! What is wrong with a body: one vocabulary for validation and healing.
//!
//! A [`Defect`] is a validation finding (the body is invalid) or a
//! quality finding (valid but poor or suspect, [`QualityDefect`]). Its
//! category, severity, entities and measurements are read from the
//! finding itself; healing's records carry it with the remedy attached,
//! never a description of it (FD2 S2).

use std::fmt;

use serde::{Deserialize, Serialize};

use super::{EntityRef, QualityDefect};
use crate::error::ValidationError;

/// Severity level for diagnostic entries.
///
/// Ordered from least to most severe. Matches popkern-bool's `Severity`
/// for cross-crate consistency.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Severity {
    /// Notable condition, no action needed.
    Info,
    /// Degraded quality — should be repaired for production use.
    Warning,
    /// Model is invalid without repair.
    Error,
    /// System-level failure or data corruption.
    Critical,
}

impl fmt::Display for Severity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Severity::Info => "info",
            Severity::Warning => "warning",
            Severity::Error => "error",
            Severity::Critical => "critical",
        })
    }
}

/// Category of a defect: what part of the model it concerns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum DefectCategory {
    /// Broken topology: closure, manifold, orientation.
    Topological,
    /// Geometric inconsistency: edge-surface deviation, containment.
    Geometric,
    /// Degenerate entities: small faces or edges, missing geometry.
    Degenerate,
    /// Tolerance violations.
    Tolerance,
    /// Import artifacts: lost topology, representation errors.
    Import,
}

impl fmt::Display for DefectCategory {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            DefectCategory::Topological => "topological",
            DefectCategory::Geometric => "geometric",
            DefectCategory::Degenerate => "degenerate",
            DefectCategory::Tolerance => "tolerance",
            DefectCategory::Import => "import",
        })
    }
}

/// What is wrong with a body: one finding of one check.
#[derive(Debug, Clone)]
pub enum Defect {
    /// The body is invalid: a validation finding.
    Invalid(ValidationError),
    /// The body is valid but poor or suspect: a healing finding.
    Quality(QualityDefect),
}

impl From<ValidationError> for Defect {
    fn from(error: ValidationError) -> Self {
        Defect::Invalid(error)
    }
}

impl From<QualityDefect> for Defect {
    fn from(defect: QualityDefect) -> Self {
        Defect::Quality(defect)
    }
}

impl Defect {
    /// The validation finding, when the defect is one, taken out.
    pub fn into_invalid(self) -> Option<ValidationError> {
        match self {
            Defect::Invalid(error) => Some(error),
            Defect::Quality(_) => None,
        }
    }

    /// The validation finding, when the defect is one.
    pub fn as_invalid(&self) -> Option<&ValidationError> {
        match self {
            Defect::Invalid(error) => Some(error),
            Defect::Quality(_) => None,
        }
    }

    /// The quality finding, when the defect is one.
    pub fn as_quality(&self) -> Option<&QualityDefect> {
        match self {
            Defect::Quality(defect) => Some(defect),
            Defect::Invalid(_) => None,
        }
    }

    /// How severe: corrupt topology links (a reference to nothing, a
    /// broken twin or cycle, a loop jumping between vertices, a vertex
    /// whose outgoing half-edge leaves elsewhere) are critical, any other
    /// invalid body an error; a quality finding has its own.
    pub fn severity(&self) -> Severity {
        match self {
            Defect::Invalid(
                ValidationError::DanglingReference { .. }
                | ValidationError::BrokenTwin { .. }
                | ValidationError::BrokenCycle { .. }
                | ValidationError::LoopJunctionMismatch { .. }
                | ValidationError::InconsistentVertex { .. },
            ) => Severity::Critical,
            Defect::Invalid(_) => Severity::Error,
            Defect::Quality(q) => q.severity(),
        }
    }

    /// What part of the model it concerns.
    pub fn category(&self) -> DefectCategory {
        match self {
            Defect::Invalid(e) => invalid_category(e),
            Defect::Quality(q) => q.category(),
        }
    }

    /// The entities it names, for selection and repair targeting.
    pub fn entities(&self) -> Vec<EntityRef> {
        match self {
            Defect::Invalid(e) => invalid_entities(e),
            Defect::Quality(q) => q.entities(),
        }
    }

    /// The measured value that triggered it, where there is one.
    pub fn measured_value(&self) -> Option<f64> {
        match self {
            Defect::Invalid(e) => match e {
                ValidationError::OpenLoop { gap, .. } | ValidationError::ShellGap { gap, .. } => {
                    Some(*gap)
                }
                ValidationError::CurveSurfaceDeviation { max_deviation, .. }
                | ValidationError::PcurveDeviation { max_deviation, .. } => Some(*max_deviation),
                _ => None,
            },
            Defect::Quality(q) => q.measured_value(),
        }
    }

    /// The threshold the measurement exceeded, where there is one.
    pub fn threshold(&self) -> Option<f64> {
        match self {
            Defect::Invalid(_) => None,
            Defect::Quality(q) => q.threshold(),
        }
    }
}

impl fmt::Display for Defect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Defect::Invalid(error) => error.fmt(f),
            Defect::Quality(defect) => defect.fmt(f),
        }
    }
}

fn invalid_category(e: &ValidationError) -> DefectCategory {
    use ValidationError as V;
    match e {
        V::Precision { .. } => DefectCategory::Tolerance,
        V::MissingSurface { .. } => DefectCategory::Degenerate,
        V::InconsistentOrientation { .. }
        | V::WindingDishonest { .. }
        | V::InnerLoopWinding { .. }
        | V::MissingPcurves { .. }
        | V::LoopPeriodWinding { .. }
        | V::PcurveDeviation { .. }
        | V::CanonicalBackward { .. }
        | V::CurveWindowOutsideSpan { .. }
        | V::OutsideSizeBox { .. }
        | V::CurveSurfaceDeviation { .. }
        | V::SelfIntersection { .. }
        | V::RegionSense { .. }
        | V::CavityOutside { .. }
        | V::TwistedSurface { .. } => DefectCategory::Geometric,
        _ => DefectCategory::Topological,
    }
}

fn invalid_entities(e: &ValidationError) -> Vec<EntityRef> {
    use ValidationError as V;
    match e {
        V::OutsideSizeBox { .. }
        | V::EulerPoincare { .. }
        | V::DanglingReference { .. }
        | V::RegionSense { .. }
        | V::CavityOutside { .. }
        | V::RegionStructure { .. }
        | V::Precision { .. } => Vec::new(),
        V::MissingSurface { face }
        | V::InconsistentOrientation { face }
        | V::TwistedSurface { face }
        | V::WindingDishonest { face, .. }
        | V::MissingPcurves { face, .. }
        | V::LoopPeriodWinding { face, .. } => vec![EntityRef::Face(*face)],
        V::InnerLoopWinding { face, loop_, .. } | V::VertexLoop { face, loop_, .. } => {
            vec![EntityRef::Loop(*loop_), EntityRef::Face(*face)]
        }
        V::RingMembership { edge, half_edge } => {
            vec![EntityRef::Edge(*edge), EntityRef::HalfEdge(*half_edge)]
        }
        V::WedgeShellMismatch { edge, .. }
        | V::RingOrder { edge, .. }
        | V::RingOrderUndecided { edge, .. }
        | V::NonManifoldEdge { edge }
        | V::CurveSurfaceDeviation { edge, .. }
        | V::CanonicalBackward { edge }
        | V::CurveWindowOutsideSpan { edge, .. }
        | V::ShellGap { edge, .. } => vec![EntityRef::Edge(*edge)],
        V::ShellDisconnected { shell, .. } | V::ShellEuler { shell, .. } => {
            vec![EntityRef::Shell(*shell)]
        }
        V::BrokenTwin { half_edge } => vec![EntityRef::HalfEdge(*half_edge)],
        V::BrokenCycle { half_edge, loop_ } => {
            vec![EntityRef::HalfEdge(*half_edge), EntityRef::Loop(*loop_)]
        }
        V::LoopJunctionMismatch {
            half_edge,
            next,
            loop_,
            ..
        } => vec![
            EntityRef::HalfEdge(*half_edge),
            EntityRef::HalfEdge(*next),
            EntityRef::Loop(*loop_),
        ],
        V::InconsistentVertex { vertex, half_edge } => {
            vec![EntityRef::Vertex(*vertex), EntityRef::HalfEdge(*half_edge)]
        }
        V::LowValence { vertex, .. } => vec![EntityRef::Vertex(*vertex)],
        V::OpenLoop { loop_, .. } => vec![EntityRef::Loop(*loop_)],
        V::SelfIntersection { face_a, face_b } => vec![EntityRef::FacePair(*face_a, *face_b)],
        V::PcurveDeviation {
            half_edge, face, ..
        } => vec![EntityRef::HalfEdge(*half_edge), EntityRef::Face(*face)],
    }
}
