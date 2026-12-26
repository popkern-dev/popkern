//! What a boolean reports beside its result.

use popkern_core::geometry::{Point3, curve_on_surface::CurveOnSurface};
use popkern_core::topology::FaceHandle;

use super::{BoolError, Classification, DiagnosticEntry, PhaseMetric, Severity, Stage};

/// Diagnostic snapshot collected during a boolean operation.
///
/// Populated on both success and failure; useful for debugging and testing.
#[derive(Debug, Default)]
pub struct BoolDiagnostics {
    /// The error that caused the operation to fail, if any.
    pub error: Option<BoolError>,
    /// Intersection curves computed in Stage 1.
    pub intersection_curves: Vec<CurveOnSurface>,
    /// Per-face classification results from Stage 3.
    pub face_classifications: Vec<(FaceHandle, Classification)>,
    /// The pipeline stage at which the operation failed, if any.
    pub failed_stage: Option<Stage>,
    /// Structured diagnostic entries with severity and entity references.
    pub entries: Vec<DiagnosticEntry>,
    /// Per-phase timing and counters (§16 telemetry).
    pub phase_metrics: Vec<PhaseMetric>,
    /// Where the operands touch without crossing (tangency design §7.3).
    pub contacts: Vec<crate::diagnostics_contacts::OperandContact>,
    /// The gaps a looser fit closed ([`crate::Fit::Within`]).
    pub fitted: Vec<crate::coincidence::Fitted>,
}

impl BoolDiagnostics {
    /// Add a diagnostic entry.
    pub fn add(&mut self, entry: DiagnosticEntry) {
        self.entries.push(entry);
    }

    /// Add an informational diagnostic.
    pub fn info(&mut self, phase: Stage, message: impl Into<String>) {
        self.entries.push(DiagnosticEntry {
            severity: Severity::Info,
            phase,
            message: message.into(),
            entities: Vec::new(),
            location: None,
            measured_value: None,
            remediation: None,
        });
    }

    /// Add a warning diagnostic.
    pub fn warn(&mut self, phase: Stage, message: impl Into<String>) {
        self.entries.push(DiagnosticEntry {
            severity: Severity::Warning,
            phase,
            message: message.into(),
            entities: Vec::new(),
            location: None,
            measured_value: None,
            remediation: None,
        });
    }

    /// Add a warning diagnostic with a 3D location (§13.1).
    pub fn warn_at(&mut self, phase: Stage, message: impl Into<String>, location: Point3) {
        self.entries.push(DiagnosticEntry {
            severity: Severity::Warning,
            phase,
            message: message.into(),
            entities: Vec::new(),
            location: Some(location),
            measured_value: None,
            remediation: None,
        });
    }

    /// Add a warning diagnostic with a measured geometric value (§13.1).
    pub fn warn_with_measure(
        &mut self,
        phase: Stage,
        message: impl Into<String>,
        measured_value: f64,
    ) {
        self.entries.push(DiagnosticEntry {
            severity: Severity::Warning,
            phase,
            message: message.into(),
            entities: Vec::new(),
            location: None,
            measured_value: Some(measured_value),
            remediation: None,
        });
    }

    /// Returns true if any entry has `Error` or `Critical` severity.
    pub fn has_errors(&self) -> bool {
        self.entries
            .iter()
            .any(|e| matches!(e.severity, Severity::Error | Severity::Critical))
    }

    /// Populate missing `Remediation` fields on every `Error`- or
    /// `Critical`-severity entry using the top-level `error`'s
    /// [`BoolError::remediation_hint`] default.
    ///
    /// Entries that already have a custom remediation are left
    /// untouched. Info / Warning entries are skipped because they
    /// don't represent failure conditions. Used by the error-exit
    /// paths in the pipeline orchestrator to guarantee that every
    /// returned `BoolDiagnostics` carries actionable remediation
    /// data (§13.4).
    pub fn fill_missing_remediations(&mut self) {
        let hint = match &self.error {
            Some(e) => e.remediation_hint(),
            None => return,
        };
        for entry in &mut self.entries {
            if entry.remediation.is_none()
                && matches!(entry.severity, Severity::Error | Severity::Critical)
            {
                entry.remediation = Some(hint.clone());
            }
        }
    }

    /// Build a diagnostic from a top-level [`BoolError`], auto-
    /// populating a single error entry with a remediation hint
    /// derived from the error variant (§13.4).
    ///
    /// Use this from failure sites that don't have enough local
    /// context to build richer diagnostics — the resulting
    /// `BoolDiagnostics` has one entry carrying the error message
    /// and the default-mapped [`Remediation`]. Call sites with
    /// richer context (measured values, 3D locations, specific
    /// entity refs) should still hand-build their entries; this
    /// builder is the floor, not the ceiling.
    pub fn from_error(error: BoolError, phase: Stage) -> Self {
        let hint = error.remediation_hint();
        let message = error.to_string();
        Self {
            error: Some(error),
            intersection_curves: Vec::new(),
            face_classifications: Vec::new(),
            failed_stage: Some(phase),
            entries: vec![DiagnosticEntry {
                severity: Severity::Error,
                phase,
                message,
                entities: Vec::new(),
                location: None,
                measured_value: None,
                remediation: Some(hint),
            }],
            phase_metrics: Vec::new(),
            contacts: Vec::new(),
            fitted: Vec::new(),
        }
    }
}
