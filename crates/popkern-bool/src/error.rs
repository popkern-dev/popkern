//! Error and diagnostic types for popkern-bool.

use popkern_core::{
    error::CoreError, geometry::Point3, geometry::curve_on_surface::CurveOnSurface,
    topology::FaceHandle,
};
use thiserror::Error;

/// The type of boolean set operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoolOperation {
    /// Compute the union of two solids (A ∪ B).
    Union,
    /// Compute the intersection of two solids (A ∩ B).
    Intersection,
    /// Subtract the second solid from the first (A − B).
    Subtraction,
}

/// Stages of the boolean pipeline, used to identify where a failure occurred.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    /// Face-face intersection curve computation.
    Intersection,
    /// Trimming faces along intersection curves.
    Split,
    /// Point-in-solid classification of face fragments.
    Classification,
    /// Selecting which fragments to keep.
    Selection,
    /// Stitching selected fragments into the result solid.
    Merge,
    /// Post-merge topological and geometric validation.
    Validation,
}

/// Classification of a face fragment relative to the opposite solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Classification {
    /// The fragment lies entirely outside the opposite solid.
    Outside,
    /// The fragment lies entirely inside the opposite solid.
    Inside,
    /// The fragment lies on the boundary and the normals are co-oriented.
    OnBoundaryCooriented,
    /// The fragment lies on the boundary and the normals are anti-parallel (crossing).
    OnBoundaryCrossing,
}

/// Classification of a 3D point relative to a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointClassification {
    /// The point is strictly inside the solid.
    Inside,
    /// The point is strictly outside the solid.
    Outside,
    /// The point lies on the boundary of the solid.
    OnBoundary,
}

/// Top-level error type for boolean operations.
#[derive(Debug, Clone, Error)]
pub enum BoolError {
    /// The two solids do not intersect; no boolean result is possible for this operation.
    #[error("solids do not intersect")]
    NoIntersection,

    /// Computing the face-face intersection curves failed.
    #[error("no intersection curve of face_a={face_a:?} and face_b={face_b:?}: {reason}")]
    IntersectionFailed {
        /// Face of the first solid.
        face_a: FaceHandle,
        /// Face of the second solid (of the same one, where a body is
        /// tested against itself).
        face_b: FaceHandle,
        /// What the solver answered.
        reason: Box<CoreError>,
    },

    /// Splitting a face along an intersection curve failed.
    #[error("face split failed on face {face:?}: {reason}")]
    SplitFailed {
        /// The face that could not be split.
        face: FaceHandle,
        /// Description of the failure.
        reason: String,
    },

    /// Point-in-solid classification failed for a face fragment.
    #[error("classification failed on face {face:?}: {reason}")]
    ClassificationFailed {
        /// The face fragment that could not be classified.
        face: FaceHandle,
        /// Description of the failure.
        reason: String,
    },

    /// Stitching fragments into the result solid failed.
    #[error("merge failed at stage {stage:?}: {reason}")]
    MergeFailed {
        /// The merge sub-stage that failed.
        stage: String,
        /// Description of the failure.
        reason: String,
    },

    /// Post-merge validation of the result solid failed.
    #[error("result validation failed: {0}")]
    ValidationFailed(String),

    /// One or both inputs are geometrically degenerate (e.g. zero-volume solid).
    #[error("degenerate input: {0}")]
    DegenerateInput(String),

    /// Two faces of the input solids are coincident, creating an ambiguous boundary.
    #[error("coincident faces: {face_a:?} and {face_b:?}")]
    CoincidentFaces {
        /// Face from the first solid.
        face_a: FaceHandle,
        /// Face from the second solid.
        face_b: FaceHandle,
    },

    /// Self-intersection trimming could not remove and re-close the
    /// unrealized region (PK-327). The input model is unchanged.
    #[error("self-intersection trim failed: {0}")]
    SelfTrimFailed(String),

    /// An error propagated from popkern-core.
    #[error(transparent)]
    CoreError(#[from] CoreError),

    /// The caller cancelled the operation via a cancellation token (§15).
    /// The input model is unchanged.
    #[error("boolean operation cancelled by caller")]
    Cancelled,

    /// The operation stopped at its limit of attempts
    /// ([`popkern_core::attempt::Budget`]). An answer: no other way is
    /// tried after it. The input models are unchanged.
    #[error(transparent)]
    AttemptsExhausted(#[from] popkern_core::attempt::AttemptsExhausted),

    /// At least one input is an open shell / sheet body and the
    /// requested operation does not yet have a sheet-aware code
    /// path (§2.3). The input model is unchanged. Callers can
    /// detect this case via [`crate::sheet::is_sheet_body`] before
    /// calling the boolean.
    #[error(
        "boolean operation on sheet body not yet supported: operand_a_is_sheet={a}, operand_b_is_sheet={b}"
    )]
    OpenShellNotSupported {
        /// True if operand A is an open shell.
        a: bool,
        /// True if operand B is an open shell.
        b: bool,
    },

    /// Interference detection failed (§13.2). The check could not
    /// determine whether the bodies overlap, typically because the
    /// underlying surface intersection or BVH lookup errored.
    #[error("interference detection failed: {0}")]
    InterferenceFailed(String),

    /// System-level resource failure (§13.2): out of memory,
    /// per-stage iteration limit exceeded, etc.
    #[error("system error: {0}")]
    SystemError(String),

    /// The result would be non-manifold: the operands touch along an
    /// edge or at a point, so the result has zero-thickness contacts
    /// (PK-964, decision D1: decline by default). The input model is
    /// unchanged; move a body or overlap it to merge the contact.
    #[error(
        "result would be non-manifold: {} zero-thickness contact(s), first at ({:.6}, {:.6}, {:.6})",
        contacts.len(),
        contacts.first().map_or(0.0, |c| c.location.x),
        contacts.first().map_or(0.0, |c| c.location.y),
        contacts.first().map_or(0.0, |c| c.location.z)
    )]
    NonManifoldResult {
        /// Where the result would touch itself, for highlighting.
        contacts: Vec<NonManifoldContact>,
    },
    /// Under `NonManifoldPolicy::SplitToManifold` the result is several
    /// manifold bodies touching at zero-thickness contacts, which no
    /// single body holds (PK-1115): the operation's `_bodies` form
    /// returns them as separate bodies, `NonManifoldPolicy::General` as
    /// one general body.
    #[error(
        "result splits into {bodies} bodies touching at {} contact(s); ask for the bodies, or for one general body",
        contacts.len()
    )]
    SplitIntoBodies {
        /// How many bodies.
        bodies: usize,
        /// Where they touch, for highlighting.
        contacts: Vec<NonManifoldContact>,
    },
    /// Under `NonManifoldPolicy::General` the result's touching pieces
    /// could not be glued into one valid general body (PK-1115).
    #[error("the touching pieces could not be glued into one general body: {reason}")]
    GeneralBodyDeclined {
        /// The glue's decline or the glued body's first validation issue.
        reason: String,
    },
    /// An operand is not a kind of body the operation accepts (a sheet
    /// given to an operation on solids).
    #[error("{operation} needs {}; operand {operand} is a {}", accepted_label(accepted), kind.label())]
    UnsupportedBodyKind {
        /// The operation.
        operation: &'static str,
        /// The operand's index among the inputs.
        operand: usize,
        /// Its kind.
        kind: popkern_core::topology::BodyKind,
        /// The kinds the operation accepts.
        accepted: &'static [popkern_core::topology::BodyKind],
    },
    /// More bodies than one operation takes at once.
    #[error("a partition takes at most {limit} bodies; {given} were given")]
    TooManyBodies {
        /// The bodies given.
        given: usize,
        /// The most it takes.
        limit: usize,
    },
    /// The operands' boundaries meet in no intersection curve, and
    /// classifying points of one against the other could not decide
    /// whether it lies inside or apart (PK-1124): every probe on the
    /// other's boundary (the bodies only touch, everywhere sampled), or
    /// probes on both sides (the boundaries cross somewhere the
    /// intersection stage did not find). The input model is unchanged.
    #[error(
        "could not decide how the bodies lie: operand {operand}'s {probes} probe point(s) against the other were {inside} inside, {outside} outside and {on_boundary} on its boundary, with no intersection curves found"
    )]
    RelationUndecided {
        /// The operand whose points were classified (0 = A, 1 = B).
        operand: usize,
        /// Probe points classified.
        probes: usize,
        /// Probes inside the other body.
        inside: usize,
        /// Probes outside it.
        outside: usize,
        /// Probes on its boundary.
        on_boundary: usize,
    },
    /// Whether a body holds a point is undecided: rays cast from it
    /// disagree, it is on no face, and its winding number about the
    /// faces is no whole number (they do not close). The operation
    /// needed the answer. The input model is unchanged.
    #[error("whether the body holds the point {point:?} is undecided: {reason}")]
    MembershipUndecided {
        /// The point.
        point: Point3,
        /// Why nothing decided.
        reason: popkern_core::answer::UndecidedReason,
    },
    /// An intersection curve cut only one of the two faces it lies on:
    /// the curves between the bodies are broken there (a branch lost, or
    /// stopped short beside a pole or a tangency), so no reading of the
    /// pieces says which to keep. The input model is unchanged.
    #[error(
        "{curves} intersection curve(s) cut only one of the two faces they lie on, first at {at:?}"
    )]
    HalfCutCurves {
        /// How many curves.
        curves: usize,
        /// A point of the first.
        at: Point3,
    },
    /// An intersection curve could not be followed any farther and stops
    /// inside both its faces, on no other curve: the rest of it is unknown.
    /// The input model is unchanged.
    #[error("the curve between faces {faces:?} stops inside them at {at:?} ({why:?})")]
    CurveGaveOut {
        /// The faces of the first and second body.
        faces: (FaceHandle, FaceHandle),
        /// Why the solver stopped.
        why: popkern_core::geometry::curve_account::CurveStop,
        /// Where.
        at: Point3,
    },
    /// Coincident copies in the result that cannot be glued into one
    /// entity (tangency design §6.1, R4.2): the construction failed to
    /// identify one point, or the copies meet in a way the glue cannot
    /// order; whether they are a contact is undecided, so they are not
    /// reported as the result's contacts. The input model is unchanged.
    #[error("vertex identity defect at {locations:?}: {reason}")]
    VertexIdentityDefect {
        /// Where the copies lie.
        locations: Vec<Point3>,
        /// Why the glue declined.
        reason: String,
    },
    /// Two operand faces come within the linear reach of each other at
    /// a point no intersection curve passes, and the contact classifier
    /// could not decide whether they touch or cross there (tangency
    /// design §4.2, I4): serving either reading would guess. The input
    /// model is unchanged.
    #[error("undecided contact between faces {faces:?} at {location:?}: {reason}")]
    UndecidedContact {
        /// Where the faces meet.
        location: Point3,
        /// Operand A's face and operand B's.
        faces: (FaceHandle, FaceHandle),
        /// The classifier's evidence (why its readings disagreed),
        /// boxed so the error stays small.
        reason: Box<popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason>,
    },
}

#[path = "error_contact.rs"]
mod error_contact;
use error_contact::accepted_label;
pub use error_contact::{ContactKind, NonManifoldContact};

#[path = "error_entry.rs"]
mod error_entry;
pub use error_entry::{DiagnosticEntry, EntityRef, Severity};

/// Per-stage timing and counter sample (§16 telemetry).
///
/// One `PhaseMetric` is recorded per pipeline stage that runs to completion.
/// `entity_count` is stage-specific: pair count for intersection, fragment
/// count for split/classify, etc.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhaseMetric {
    /// Which pipeline stage this measurement covers.
    pub stage: Stage,
    /// Wall-clock duration of the stage, or `None` on platforms
    /// without a monotonic clock (see `popkern_core::time::Stopwatch`).
    pub duration: Option<std::time::Duration>,
    /// Stage-specific entity count (pairs, fragments, etc.).
    pub entity_count: usize,
}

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
        }
    }
}

#[path = "error_remediation_types.rs"]
mod error_remediation_types;
pub use error_remediation_types::{
    RemediatedError, Remediation, RemediationAction, RemediationContext,
};

// `BoolError::remediation_hint{,_with_context}` lives in
// `crate::error_remediation` to keep this file under the 500-line cap.
