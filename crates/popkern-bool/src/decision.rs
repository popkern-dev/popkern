//! Decisions made in popkern-bool (`docs/architecture/decision-records.md`):
//! one variant per site, emitted through `popkern_core::decision::emit`,
//! each carrying its evidence as typed data. A decision that wraps an
//! error carries the error itself.
//!
//! [`BoolDecision::render`](DecisionDetail::render) writes the shadow
//! line each site wrote before records existed, text for text.

use popkern_core::euler::EulerError;

pub use crate::chart_walk_fallback::{ChartWalkFallbackEvent, ChartWalkFallbackReason};
pub use crate::classify::RayVotes;
pub use crate::complex_shadow::ComplexShadowEvent;
pub use crate::error::NonManifoldContact;
pub use crate::error::{BoolError, BoolOperation, PointClassification};
pub use crate::history_check::{HistoryDisagreement, Mismatch};
pub use crate::merge::tiny_edges::{TinyEdge, TinyEdgeReason};
pub use crate::operation::contact_sides::{Relation, Sides};
pub use crate::operation::relation_probes::ProbeTally;
pub use crate::parallel::ff_parallel::ff_parallel_contacts::FaceContact;
pub use crate::partition::SetExpr;
pub use crate::propagation_report::PropagationDecline;
pub use crate::sheet::SheetOperationKind;
pub use crate::slivers::{Sliver, SliverKind, SliverLeft};
pub use crate::sub_tolerance::SubToleranceFeature;
pub use crate::tolerance_zone::pave_blocks::BlockOwner;
pub use crate::tolerance_zone::resolve::ResolutionDecline;
pub use crate::tolerance_zone::shadow::ResolutionShadow;

#[path = "decision_detail.rs"]
mod detail;
#[path = "decision_evidence.rs"]
mod evidence;
#[cfg(test)]
#[path = "decision_register_tests.rs"]
mod register_tests;
#[cfg(test)]
#[path = "decision_tests.rs"]
mod tests;

pub use evidence::{BodyCounts, GeneralDeclineCause, MissedContactSearch, OracleVerdict};

/// A decision made in popkern-bool.
#[derive(Debug, Clone)]
pub enum BoolDecision {
    /// An operand's relation to the other body was undecided: no
    /// intersection curve, and its probes disagree or all lie on the
    /// boundary (`BoolError::RelationUndecided`).
    RelationUndecided {
        /// The operand whose relation was undecided.
        operand: usize,
        /// Probes cast.
        probes: usize,
        /// Probes inside the other body.
        inside: usize,
        /// Probes outside it.
        outside: usize,
        /// Probes on its boundary.
        on_boundary: usize,
    },
    /// Rays cast from a point disagreed on whether a body holds it, or
    /// none was conclusive: its distance from the faces or its winding
    /// number about them decided.
    RaysDisputed {
        /// The rays' votes.
        votes: RayVotes,
        /// Where the point lies.
        settled: PointClassification,
    },
    /// As `RaysDisputed`, and nothing decided: the faces do not close.
    RaysUndecided {
        /// The rays' votes.
        votes: RayVotes,
    },
    /// The pipeline declined a union of bodies meeting in no curve; it
    /// was answered by where the operands touch.
    TouchingUnionAnswer {
        /// The pipeline's decline.
        declined: BoolError,
    },
    /// Faces whose runs through a pinch vertex each bound a piece were
    /// split there (canonical form).
    PinchFaceSplit {
        /// Faces split.
        faces: usize,
    },
    /// A pinch the operands' tangent crossings make that the result's
    /// topology does not hold: the body lost an arm and is declined.
    TangentPinchUnmet {
        /// The pinches not held.
        unmet: Vec<NonManifoldContact>,
    },
    /// A contact curve core could not imprint was left unmarked
    /// (recorded temporary containment).
    ContactCurveUnmarked {
        /// The imprint's decline.
        error: EulerError,
    },
    /// A record stops inside both its faces, on no other record, because the
    /// solver found no way on: a curve cut short.
    CurveGaveOut {
        /// The faces of the first and second body.
        faces: (
            popkern_core::topology::FaceHandle,
            popkern_core::topology::FaceHandle,
        ),
        /// Why the solver stopped.
        why: popkern_core::geometry::curve_account::CurveStop,
        /// Where.
        at: popkern_core::geometry::Point3,
    },
    /// A trace inside an area both faces cover, no curve of theirs, dropped.
    TraceInSharedArea {
        /// The faces of the first and second body.
        faces: (
            popkern_core::topology::FaceHandle,
            popkern_core::topology::FaceHandle,
        ),
        /// Where it stopped.
        at: popkern_core::geometry::Point3,
    },
    /// Two faces are one place over part of the area both cover and apart
    /// over the rest: they are solved as any other pair.
    SamePlaceInPart {
        /// The faces of the two bodies.
        faces: (
            popkern_core::topology::FaceHandle,
            popkern_core::topology::FaceHandle,
        ),
        /// Where they are one.
        within: popkern_core::geometry::Point3,
        /// Where they are not.
        beyond: popkern_core::geometry::Point3,
    },
    /// Two faces near enough to be one place were held apart: they stood in
    /// a row of faces that are not all one place.
    SamePlaceCut {
        /// The faces of the two bodies.
        faces: (
            popkern_core::topology::FaceHandle,
            popkern_core::topology::FaceHandle,
        ),
        /// The gap between them.
        gap: f64,
    },
    /// A looser fit ([`crate::Fit::Within`]) joined two faces that stood
    /// apart.
    GapClosed(crate::coincidence::Fitted),
    /// A post-construction search found a touch construction missed.
    MissedContact {
        /// Which search found it.
        search: MissedContactSearch,
        /// The touches found.
        contacts: Vec<NonManifoldContact>,
    },
    /// Bodies meeting in no curve were classified by their touches'
    /// sides, the probes not deciding.
    ContactSidesDecided {
        /// The relation the touches say.
        relation: Relation,
        /// The first body's probes against the second.
        forward: ProbeTally,
        /// The second body's probes against the first, when cast.
        reverse: Option<ProbeTally>,
    },
    /// The touches' sides and the probes contradict each other.
    ContactSidesContradicted {
        /// What the touches say.
        sides: Sides,
        /// What the probes say.
        probed: Option<Relation>,
    },
    /// The touches of bodies meeting in no curve say different
    /// relations: the probes decided alone, or the boolean declined.
    TouchesDisagree {
        /// What the probes say.
        probed: Option<Relation>,
    },
    /// Nothing tells where a face of an imprinted body lies relative to
    /// the tool (`FaceClass::Unclassified`).
    ImprintFaceUndecided {
        /// The face of the imprinted body.
        face: popkern_core::topology::FaceHandle,
    },
    /// The vertex table can't say which places are one vertex: the boolean
    /// declines (`BoolError::VerticesUndecided`).
    VerticesUndecided {
        /// Why the table declined.
        why: ResolutionDecline,
    },
    /// A surface contact undecided within the linear reach on both
    /// faces, with no record of the pair through it: the boolean
    /// declines (`BoolError::UndecidedContact`).
    UndecidedContact {
        /// The contact.
        contact: FaceContact,
        /// Why the classifier could not decide.
        reason: popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason,
    },
    /// The partition's imprint declined; the imprint split the target
    /// along the intersection curves instead.
    ImprintFallback {
        /// The partition's decline.
        declined: BoolError,
    },
    /// The complex declined; the cellular classifier decided.
    PrimaryFallback {
        /// The operation.
        operation: BoolOperation,
        /// The complex's decline, when it reported one.
        declined: Option<BoolError>,
    },
    /// The N-ary partition declined; the pairwise fold (or the
    /// disjunctive predicate's evaluation) served.
    PartitionFallback {
        /// Operand bodies.
        bodies: usize,
        /// The selection, or `None` for a predicate selection.
        expr: Option<SetExpr>,
        /// The partition's decline.
        declined: BoolError,
    },
    /// The sheet operation's complex route declined; the planar split
    /// or imprint-and-trim path served.
    PartitionFallbackSheet {
        /// The sheet operation.
        kind: SheetOperationKind,
        /// The complex route's decline.
        declined: BoolError,
    },
    /// The glue at construction's touches declined; the detecting glue
    /// decided (recorded temporary containment).
    GlueAtTouchesFallback {
        /// The touch glue's decline, or `None` when it glued an
        /// invalid body.
        glue: Option<EulerError>,
    },
    /// The general policy's glue declined.
    GeneralDeclined {
        /// Why.
        cause: GeneralDeclineCause,
    },
    /// Gluing coincident copies declined while reading contacts.
    CoincidentGlueDeclined {
        /// The glue's decline.
        error: EulerError,
    },
    /// Vertex and edge copies the identity repair joined.
    IdentityRepair {
        /// Entities joined.
        repaired: usize,
    },
    /// The boolean declined between two faces and was run again with one of
    /// them nudged.
    NudgeFallback {
        /// The operation.
        operation: BoolOperation,
        /// Its decline with both where they were given.
        declined: BoolError,
    },
    /// A result made with one face nudged served, the face brought back.
    NudgeServed {
        /// The operation.
        operation: BoolOperation,
        /// Which operand the face is of.
        operand: usize,
        /// The face.
        face: popkern_core::topology::FaceHandle,
        /// How far it was moved along its normal.
        step: f64,
    },
    /// A solid was cut by the plane nearest a sheet that is only nearly
    /// flat: the cut's shape is approximate.
    SheetFlattened {
        /// How far the sheet's vertices lie off the plane at most.
        deviation: f64,
    },
    /// A feature at or under the linear tolerance resolved as a
    /// coincidence.
    SubTolerance(SubToleranceFeature),
    /// A sliver was taken out of the result.
    SliverCured(Sliver),
    /// A sliver was left in the result.
    SliverLeft {
        /// The sliver.
        sliver: Sliver,
        /// Why it stands.
        why: SliverLeft,
    },
    /// An edge that bounded nothing was taken out before the faces were
    /// walked.
    TinyEdgeCollapsed(TinyEdge),
    /// The chart substrate declined a face; it walked on the 3D-Newell
    /// fallback.
    ChartWalkFallback(ChartWalkFallbackEvent),
    /// A verdict-propagation component declined to per-fragment
    /// classification.
    PropagationDecline(PropagationDecline),
    /// One comparison of the complex against the cellular classifier.
    ComplexShadow(ComplexShadowEvent),
    /// The vertex table's resolution beside the graph's identity.
    ResolutionShadow(ResolutionShadow),
    /// The shortcut oracle's comparison.
    ShortcutOracle {
        /// The shortcut.
        shortcut: &'static str,
        /// The operation.
        operation: BoolOperation,
        /// What it found.
        verdict: OracleVerdict,
    },
    /// A result entity said to be a piece of operand entities it does not
    /// lie on, or lying on one it is not said to be a piece of
    /// (`history_check`).
    HistoryDisagreement(HistoryDisagreement),
    /// A pass the vertex table subsumes changed something.
    SubsumedPass {
        /// The pass.
        pass: &'static str,
        /// Edits made.
        count: usize,
        /// The largest distance moved.
        moved: f64,
    },
    /// The face-pair pass's contact discovery.
    ContactDiscovery {
        /// Unique face pairs solved.
        pairs: usize,
        /// Pairs searched for contacts.
        searched: usize,
        /// Contacts found.
        contacts: usize,
        /// Contacts kept.
        kept: usize,
        /// Wall time of the solves (a measurement of the run).
        solve_ms: f64,
    },
}
