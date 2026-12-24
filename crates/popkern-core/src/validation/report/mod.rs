//! Check reports: what was checked on a body, what was skipped and why,
//! and what was found (FD2 of the foundations plan, design
//! `docs/architecture/check-reports.md`).
//!
//! Every check of a body is one [`BodyCheck`]; the checks run in an
//! order a [`CheckProfile`] names, and each leaves a [`CheckOutcome`] in
//! the [`CheckReport`]: passed, passed where it could measure, failed
//! with its defects, or skipped with its reason. `validate()` and
//! `validate_all()` are profiles of the same table (`table.rs`), so a
//! caller holding `Ok(())` from `validate()` can ask which checks never
//! ran. A body keeps the report of its last check while its content is
//! unchanged (`kept.rs`).

mod carries;
pub(crate) mod content_hasher;
mod coverage;
mod defect;
mod entity;
mod healing_checks;
mod kept;
mod quality;
mod run;
mod table;

pub use carries::{CarriesBodies, HeldInSizeBox, keep_made_report, keep_serving_report};
pub use defect::{Defect, DefectCategory, Severity};
pub use entity::EntityRef;
pub use kept::ContentDigest;
pub(crate) use kept::KeptReport;
pub use quality::{KnotSite, QualityDefect, QualityMeasure, SmallFaceKind};

use crate::error::ValidationError;
use crate::healing::options::AnalysisOptions;

/// One check of a body.
///
/// The variants follow `validate_all`'s order (the size box first:
/// past it no other measurement holds). Each names what it
/// examines; the measurement is the `validate_*` method of the same
/// name in `popkern_core::validation`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BodyCheck {
    /// The body lies within the size box.
    SizeBox,
    /// V − E + 2F − L = 2(S − G) per solid, any genus.
    EulerPoincare,
    /// Every reachable loop, face and shell exists and owns its parts.
    TopologyReferences,
    /// Every half-edge has a twin whose twin is it.
    HalfEdgePairing,
    /// Following `next` round a loop returns to its start.
    HalfEdgeCycles,
    /// Each half-edge ends where its successor starts.
    LoopJunctions,
    /// Each vertex's outgoing half-edge leaves it.
    VertexConsistency,
    /// Each edge has the uses a manifold edge has.
    ManifoldEdges,
    /// No vertex of valence under two.
    VertexValence,
    /// Each ring holds every fin of its edge.
    RingMembership,
    /// A ring of more than two fins is in radial order.
    RingOrder,
    /// Each wedge lies in one shell.
    Wedges,
    /// Shells are connected closed surfaces.
    ShellCells,
    /// Regions are well formed (the outside a void, others bounded).
    Regions,
    /// Vertex loops name their vertex and lie on their face.
    VertexLoops,
    /// Every face has a surface (an edge may lack a curve; a face may
    /// not lack its surface).
    SurfacePresence,
    /// Each face's surface has a non-degenerate normal at a sample
    /// point. Agreement of neighbouring faces' normals is not this
    /// check's (its own docs defer it): winding honesty and region sense
    /// read orientation.
    FaceOrientation,
    /// A face's orientation flag agrees with its outer loop's winding.
    WindingHonesty,
    /// Holes wind against their outer loop.
    InnerLoopWinding,
    /// Faces with surfaces have pcurves on their loops.
    PcurvePresence,
    /// A face's loops bound a region of a periodic chart.
    LoopPeriodWinding,
    /// Pcurves run along their edges.
    PcurveConsistency,
    /// Closed edges' twin pcurves oppose, the canonical side forward.
    CanonicalForward,
    /// Arc and ellipse windows lie inside their declared spans.
    CurveWindow,
    /// Each loop closes in space.
    LoopClosure,
    /// Edge curves lie on their faces' surfaces within the edge's band.
    CurveSurface,
    /// Each edge's ends meet its vertices.
    Watertight,
    /// Entity tolerances lie between the numerical floor and the
    /// body's imprecision bound.
    Precision,
    /// No two faces cross.
    SelfIntersection,
    /// A solid region's faces point out of its material.
    RegionSense,
    /// No Gregory face folds over itself.
    GregoryFolds,
    // Healing's detectors (the `Healing` profile): a valid body's poor or
    // suspect features, each a `QualityDefect`.
    /// Loops whose non-adjacent edges pass within the tolerance.
    LoopSimplicity,
    /// Edges shorter than the minimum length.
    ShortEdges,
    /// Edges with no curve.
    MissingCurves,
    /// Faces under the size threshold.
    SmallFaces,
    /// Zero-length edges at surface singularities.
    SingularityEdges,
    /// Near-degenerate or distorted surface parameterizations.
    ParameterizationQuality,
    /// Self-overlapping surface parameterizations.
    SelfOverlappingParameterization,
    /// Pcurve points outside their surface's parameter domain.
    PcurveDomain,
    /// Periodic faces with no seam edge.
    LostSeams,
    /// Faces at a singularity with no degenerate edge.
    LostSingularities,
    /// Entity tolerances far from the model's.
    ToleranceScale,
    /// Vertices suspiciously near the origin.
    CoordinateArtifacts,
    /// B-spline knots that drop continuity.
    KnotDiscontinuities,
    /// A quality profile's dimensions.
    QualityProfile,
}

/// Which checks run, in what order, collecting what.
///
/// Each profile is one of the entry points validation has always had;
/// its check list is its old method's, in its old order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CheckProfile {
    /// `BRep::validate()`: eleven checks, the first finding of each,
    /// stopping at the first failure.
    Fast,
    /// `BRep::validate_collect_structural()`: the same eleven, every
    /// check run, every finding a check offers collected.
    Structural,
    /// `BRep::validate_collect_fast()`: `Structural` and the Gregory
    /// fold check.
    StructuralWithFolds,
    /// Part's serving gate: `Fast`, then the curve-surface check (first
    /// finding), stopping at the first failure.
    Serving,
    /// `BRep::validate_all()`: every validation check.
    Full,
    /// Healing's analysis: `Full` and healing's own detectors, filtered
    /// by the request's categories (`healing::options::CheckSet`).
    Healing,
}

/// How many of a check's findings a report holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Findings {
    /// The first finding only: the check, or the profile, stops there.
    /// A count of defects is then a lower bound.
    First,
    /// Every finding the check makes.
    All,
}

/// Why a check did not run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SkipReason {
    /// The profile leaves it out.
    NotInProfile,
    /// The profile stops at the first failure, and `failed` failed
    /// before this check's turn.
    StoppedAtFailure {
        /// The check that failed.
        failed: BodyCheck,
    },
    /// Its precondition failed: it needs `needs` to have passed (a
    /// broken body gives false crossings; a body crossing itself has no
    /// inside to judge its faces by).
    PreconditionFailed {
        /// The check whose result this one needs.
        needs: BodyCheck,
    },
}

/// What became of one check.
#[derive(Debug, Clone)]
pub enum CheckOutcome {
    /// Ran over everything it examines and found nothing.
    Passed,
    /// Ran and found nothing where it could measure; the entities it
    /// could not measure are listed.
    PassedWhereMeasured {
        /// Entities the check passed without measuring.
        unmeasured: Vec<EntityRef>,
    },
    /// Ran and found defects.
    Failed {
        /// What it found.
        defects: Vec<Defect>,
        /// Whether that is every finding or the first.
        findings: Findings,
        /// Entities it could not measure, if any.
        unmeasured: Vec<EntityRef>,
    },
    /// Did not run.
    Skipped(SkipReason),
}

impl CheckOutcome {
    /// Whether the check ran.
    pub fn ran(&self) -> bool {
        !matches!(self, CheckOutcome::Skipped(_))
    }

    /// Whether the check ran and found something.
    pub fn failed(&self) -> bool {
        matches!(self, CheckOutcome::Failed { .. })
    }
}

/// What to check: a profile and, for the checks that need them, their
/// parameters (validation's checks read the body's own tolerance;
/// healing's take the analysis options explicitly).
#[derive(Debug, Clone)]
pub struct CheckRequest {
    /// The checks to run.
    pub profile: CheckProfile,
    /// Healing's tolerance, categories and quality tier; `None` reads
    /// the body's tolerance with every category.
    pub analysis: Option<AnalysisOptions>,
}

impl CheckRequest {
    /// A request for `profile`.
    pub fn new(profile: CheckProfile) -> Self {
        Self {
            profile,
            analysis: None,
        }
    }

    /// Healing's analysis with `options`.
    pub fn healing(options: AnalysisOptions) -> Self {
        Self {
            profile: CheckProfile::Healing,
            analysis: Some(options),
        }
    }
}

/// The checks of one body, at one moment, in the order they ran.
///
/// Every check of the table appears once: a check the profile leaves
/// out is `Skipped(NotInProfile)`, so a reader sees by name what was
/// never looked at.
#[derive(Debug, Clone)]
pub struct CheckReport {
    profile: CheckProfile,
    outcomes: Vec<(BodyCheck, CheckOutcome)>,
}

/// Two reports are equal when they hold the same profile and the same
/// outcomes: compared by their `Debug` rendering, which prints every
/// handle and every float exactly (`ValidationError` has no
/// `PartialEq`; a report beside a decision log in a replay row keeps the
/// row's).
impl PartialEq for CheckReport {
    fn eq(&self, other: &Self) -> bool {
        self.profile == other.profile
            && format!("{:?}", self.outcomes) == format!("{:?}", other.outcomes)
    }
}

impl CheckReport {
    /// The profile the report was made with.
    pub fn profile(&self) -> CheckProfile {
        self.profile
    }

    /// Every check and its outcome: the profile's checks in the order
    /// they ran, then the checks it leaves out.
    pub fn outcomes(&self) -> &[(BodyCheck, CheckOutcome)] {
        &self.outcomes
    }

    /// The outcome of `check`.
    pub fn outcome(&self, check: BodyCheck) -> Option<&CheckOutcome> {
        self.outcomes
            .iter()
            .find_map(|(c, o)| (*c == check).then_some(o))
    }

    /// Every defect found, in the order the checks ran.
    pub fn defects(&self) -> impl Iterator<Item = &Defect> {
        self.outcomes.iter().flat_map(|(_, o)| match o {
            CheckOutcome::Failed { defects, .. } => defects.as_slice(),
            _ => &[],
        })
    }

    /// The checks that did not run, with their reasons.
    pub fn skipped(&self) -> impl Iterator<Item = (BodyCheck, SkipReason)> + '_ {
        self.outcomes.iter().filter_map(|(c, o)| match o {
            CheckOutcome::Skipped(reason) => Some((*c, *reason)),
            _ => None,
        })
    }

    /// Entities a check passed without measuring, with the check.
    pub fn unmeasured(&self) -> impl Iterator<Item = (BodyCheck, &EntityRef)> {
        self.outcomes.iter().flat_map(|(c, o)| {
            let list: &[EntityRef] = match o {
                CheckOutcome::PassedWhereMeasured { unmeasured }
                | CheckOutcome::Failed { unmeasured, .. } => unmeasured,
                _ => &[],
            };
            list.iter().map(move |e| (*c, e))
        })
    }

    /// Every check of the profile ran over everything it examines and
    /// found nothing.
    pub fn checked_clean(&self) -> bool {
        self.clean_where_measured() && self.unmeasured().next().is_none()
    }

    /// Every check of the profile ran and found nothing where it could
    /// measure (see [`CheckReport::unmeasured`] for the rest).
    pub fn clean_where_measured(&self) -> bool {
        self.outcomes.iter().all(|(_, o)| match o {
            CheckOutcome::Passed | CheckOutcome::PassedWhereMeasured { .. } => true,
            CheckOutcome::Failed { .. } => false,
            CheckOutcome::Skipped(reason) => *reason == SkipReason::NotInProfile,
        })
    }

    /// Whether every check of `profile` ran in this report, every
    /// finding collected where `profile` collects all: read from the
    /// outcomes, so a report stands in for a profile only when it holds
    /// what that profile would have found.
    pub fn covers(&self, profile: CheckProfile) -> bool {
        let wanted = table::profile_checks(profile);
        let collects = table::collects_all(profile);
        wanted.iter().all(|check| match self.outcome(*check) {
            Some(CheckOutcome::Passed | CheckOutcome::PassedWhereMeasured { .. }) => true,
            Some(CheckOutcome::Failed { findings, .. }) => {
                !collects || *findings == Findings::All || !table::has_all_form(*check)
            }
            _ => false,
        })
    }

    /// The first defect, as the error `validate()` returns.
    pub fn first_error(&self) -> Option<&ValidationError> {
        self.defects().find_map(Defect::as_invalid)
    }

    /// The first defect, as the error `validate()` returns, taking the
    /// report apart.
    pub fn into_first_error(self) -> Option<ValidationError> {
        self.into_errors().into_iter().next()
    }

    /// Every validation finding, in order, taking the report apart.
    pub fn into_errors(self) -> Vec<ValidationError> {
        self.outcomes
            .into_iter()
            .flat_map(|(_, o)| match o {
                CheckOutcome::Failed { defects, .. } => defects,
                _ => Vec::new(),
            })
            .filter_map(Defect::into_invalid)
            .collect()
    }

    /// Every validation finding, in order, as `validate_all()` returns.
    pub fn errors(&self) -> Vec<ValidationError> {
        self.defects()
            .filter_map(Defect::as_invalid)
            .cloned()
            .collect()
    }
}

#[cfg(test)]
mod methods_before_table;
#[cfg(test)]
#[path = "report_tests.rs"]
mod tests;
