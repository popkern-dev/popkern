//! The one table of checks, and each profile's ordered list over it.
//!
//! A check's runner calls the `validate_*` method that measures it, in
//! its first-finding form or, where it has one and the profile collects
//! every finding, its collect-all form. Each profile's list is its old
//! method's calls in their old order (`validate()`, the two collect
//! forms, Part's serving gate, `validate_all()`); `report_tests.rs`
//! holds the old methods and compares.

use slotmap::SecondaryMap;

use super::coverage;
use super::{BodyCheck, CheckProfile, CheckRequest, Defect, EntityRef, Findings};
use crate::error::ValidationError;
use crate::geometry::Point3;
use crate::topology::{BRep, EdgeHandle};

/// What one check found on one run.
pub(super) struct CheckRun {
    pub(super) defects: Vec<Defect>,
    pub(super) findings: Findings,
    pub(super) unmeasured: Vec<EntityRef>,
}

/// Work shared by checks of one run: each edge's curve ends, read once
/// by loop closure and watertightness (PK-815).
#[derive(Default)]
pub(super) struct RunCache {
    ends: Option<SecondaryMap<EdgeHandle, (Point3, Point3)>>,
}

impl RunCache {
    fn ends(&mut self, brep: &BRep) -> &SecondaryMap<EdgeHandle, (Point3, Point3)> {
        self.ends.get_or_insert_with(|| brep.edge_curve_endpoints())
    }
}

/// Every check: validation's in `validate_all`'s order, then healing's.
pub(super) const ALL_CHECKS: [BodyCheck; 45] = [
    BodyCheck::SizeBox,
    BodyCheck::EulerPoincare,
    BodyCheck::TopologyReferences,
    BodyCheck::HalfEdgePairing,
    BodyCheck::HalfEdgeCycles,
    BodyCheck::LoopJunctions,
    BodyCheck::VertexConsistency,
    BodyCheck::ManifoldEdges,
    BodyCheck::VertexValence,
    BodyCheck::RingMembership,
    BodyCheck::RingOrder,
    BodyCheck::Wedges,
    BodyCheck::ShellCells,
    BodyCheck::Regions,
    BodyCheck::VertexLoops,
    BodyCheck::SurfacePresence,
    BodyCheck::FaceOrientation,
    BodyCheck::WindingHonesty,
    BodyCheck::InnerLoopWinding,
    BodyCheck::PcurvePresence,
    BodyCheck::LoopPeriodWinding,
    BodyCheck::PcurveConsistency,
    BodyCheck::CanonicalForward,
    BodyCheck::CurveWindow,
    BodyCheck::LoopClosure,
    BodyCheck::CurveSurface,
    BodyCheck::Watertight,
    BodyCheck::Precision,
    BodyCheck::SelfIntersection,
    BodyCheck::RegionSense,
    BodyCheck::GregoryFolds,
    BodyCheck::LoopSimplicity,
    BodyCheck::ShortEdges,
    BodyCheck::MissingCurves,
    BodyCheck::SmallFaces,
    BodyCheck::SingularityEdges,
    BodyCheck::ParameterizationQuality,
    BodyCheck::SelfOverlappingParameterization,
    BodyCheck::PcurveDomain,
    BodyCheck::LostSeams,
    BodyCheck::LostSingularities,
    BodyCheck::ToleranceScale,
    BodyCheck::CoordinateArtifacts,
    BodyCheck::KnotDiscontinuities,
    BodyCheck::QualityProfile,
];

/// `validate_all()`'s checks: every validation check.
const FULL: usize = 31;

/// `validate()`'s checks, in its order.
const FAST: [BodyCheck; 12] = [
    BodyCheck::SizeBox,
    BodyCheck::EulerPoincare,
    BodyCheck::HalfEdgePairing,
    BodyCheck::HalfEdgeCycles,
    BodyCheck::LoopJunctions,
    BodyCheck::VertexConsistency,
    BodyCheck::ManifoldEdges,
    BodyCheck::VertexValence,
    BodyCheck::FaceOrientation,
    BodyCheck::LoopClosure,
    BodyCheck::Watertight,
    BodyCheck::Precision,
];

/// `validate_collect_fast()`'s checks: the structural ones, then folds.
const STRUCTURAL_WITH_FOLDS: [BodyCheck; 13] = [
    BodyCheck::SizeBox,
    BodyCheck::EulerPoincare,
    BodyCheck::HalfEdgePairing,
    BodyCheck::HalfEdgeCycles,
    BodyCheck::LoopJunctions,
    BodyCheck::VertexConsistency,
    BodyCheck::ManifoldEdges,
    BodyCheck::VertexValence,
    BodyCheck::FaceOrientation,
    BodyCheck::LoopClosure,
    BodyCheck::Watertight,
    BodyCheck::Precision,
    BodyCheck::GregoryFolds,
];

/// Part's serving gate: `validate()`, then the curve-surface check.
const SERVING: [BodyCheck; 13] = [
    BodyCheck::SizeBox,
    BodyCheck::EulerPoincare,
    BodyCheck::HalfEdgePairing,
    BodyCheck::HalfEdgeCycles,
    BodyCheck::LoopJunctions,
    BodyCheck::VertexConsistency,
    BodyCheck::ManifoldEdges,
    BodyCheck::VertexValence,
    BodyCheck::FaceOrientation,
    BodyCheck::LoopClosure,
    BodyCheck::Watertight,
    BodyCheck::Precision,
    BodyCheck::CurveSurface,
];

/// A profile's checks, in the order it runs them.
pub(super) fn profile_checks(profile: CheckProfile) -> &'static [BodyCheck] {
    match profile {
        CheckProfile::Fast | CheckProfile::Structural => &FAST,
        CheckProfile::StructuralWithFolds => &STRUCTURAL_WITH_FOLDS,
        CheckProfile::Serving => &SERVING,
        CheckProfile::Full => &ALL_CHECKS[..FULL],
        CheckProfile::Healing => &ALL_CHECKS,
    }
}

/// Whether a profile collects every finding (else the first of each
/// check, stopping at the first failure).
pub(super) fn collects_all(profile: CheckProfile) -> bool {
    match profile {
        CheckProfile::Fast | CheckProfile::Serving => false,
        CheckProfile::Structural
        | CheckProfile::StructuralWithFolds
        | CheckProfile::Full
        | CheckProfile::Healing => true,
    }
}

/// Whether a check has a collect-all form beside its first-finding one.
pub(super) fn has_all_form(check: BodyCheck) -> bool {
    matches!(check, BodyCheck::CurveSurface | BodyCheck::Precision)
}

fn first(result: Result<(), ValidationError>) -> CheckRun {
    CheckRun {
        defects: result.err().into_iter().map(Defect::Invalid).collect(),
        findings: Findings::First,
        unmeasured: Vec::new(),
    }
}

fn all(defects: Vec<ValidationError>) -> CheckRun {
    CheckRun {
        defects: defects.into_iter().map(Defect::Invalid).collect(),
        findings: Findings::All,
        unmeasured: Vec::new(),
    }
}

/// Run one check, every finding when `collect` and the check offers it,
/// with every entity it passed without measuring.
pub(super) fn run_check(
    brep: &BRep,
    check: BodyCheck,
    collect: bool,
    request: &CheckRequest,
    cache: &mut RunCache,
) -> CheckRun {
    let mut run = match super::healing_checks::run(brep, check, request) {
        Some(run) => run,
        None => measure(brep, check, collect, cache),
    };
    coverage::missing_geometry(brep, coverage::needs(check), &mut run.unmeasured);
    if check == BodyCheck::Watertight {
        coverage::residual_edges(brep, &mut run.unmeasured);
    }
    coverage::dedup(&mut run.unmeasured);
    run
}

fn with_unmeasured(
    defects: Vec<ValidationError>,
    findings: Findings,
    unmeasured: Vec<EntityRef>,
) -> CheckRun {
    CheckRun {
        defects: defects.into_iter().map(Defect::Invalid).collect(),
        findings,
        unmeasured,
    }
}

fn measure(brep: &BRep, check: BodyCheck, collect: bool, cache: &mut RunCache) -> CheckRun {
    let mut unmeasured = Vec::new();
    match check {
        BodyCheck::SizeBox => first(brep.require_size_box()),
        BodyCheck::EulerPoincare => first(brep.validate_euler_poincare_any_genus()),
        BodyCheck::TopologyReferences => first(brep.validate_topology_references()),
        BodyCheck::HalfEdgePairing => first(brep.validate_half_edge_pairing()),
        BodyCheck::HalfEdgeCycles => first(brep.validate_half_edge_cycles()),
        BodyCheck::LoopJunctions => first(brep.validate_loop_junctions()),
        BodyCheck::VertexConsistency => first(brep.validate_vertex_consistency()),
        BodyCheck::ManifoldEdges => first(brep.validate_manifold_edges()),
        BodyCheck::VertexValence => first(brep.validate_vertex_valence()),
        BodyCheck::RingMembership => all(brep.validate_ring_membership_all()),
        BodyCheck::RingOrder => all(brep.validate_ring_order_all()),
        BodyCheck::Wedges => all(brep.validate_wedges_all()),
        BodyCheck::ShellCells => all(brep.validate_shell_cells_all()),
        BodyCheck::Regions => all(brep.validate_regions_all()),
        BodyCheck::VertexLoops => all(brep.validate_vertex_loops_all()),
        BodyCheck::SurfacePresence => all(brep.validate_surface_presence_all()),
        BodyCheck::FaceOrientation => first(brep.validate_face_orientation()),
        BodyCheck::WindingHonesty => {
            let mut defects = Vec::new();
            for v in brep.audit_winding_honesty() {
                match v.honest {
                    Some(false) => defects.push(ValidationError::WindingDishonest {
                        face: v.face,
                        signed_uv_area: v.signed_uv_area,
                        orientation: v.orientation,
                    }),
                    Some(true) => {}
                    None => unmeasured.push(EntityRef::Face(v.face)),
                }
            }
            with_unmeasured(defects, Findings::All, unmeasured)
        }
        BodyCheck::InnerLoopWinding => {
            let defects = brep.inner_loop_winding_findings(&mut unmeasured);
            with_unmeasured(defects, Findings::All, unmeasured)
        }
        BodyCheck::PcurvePresence => all(brep.validate_pcurve_presence_all()),
        BodyCheck::LoopPeriodWinding => {
            let faces: Vec<_> = brep.faces.keys().collect();
            let defects = brep.loop_period_winding_findings(&faces, &mut unmeasured);
            with_unmeasured(defects, Findings::All, unmeasured)
        }
        BodyCheck::PcurveConsistency => all(brep.validate_pcurve_consistency_all()),
        BodyCheck::CanonicalForward => {
            use crate::validation::CanonicalForwardState as State;
            let mut defects = Vec::new();
            for v in brep.audit_canonical_forward() {
                match v.state {
                    State::Violated | State::ViolatedByChain { .. } => {
                        defects.push(ValidationError::CanonicalBackward { edge: v.edge });
                    }
                    State::Indeterminate(_) => unmeasured.push(EntityRef::Edge(v.edge)),
                    State::Ok | State::OkByChain { .. } => {}
                }
            }
            with_unmeasured(defects, Findings::All, unmeasured)
        }
        BodyCheck::CurveWindow => all(brep.validate_curve_window_all()),
        BodyCheck::LoopClosure => {
            let ends = cache.ends(brep);
            first(brep.validate_loop_closure_with(ends))
        }
        BodyCheck::CurveSurface => {
            let (defects, unmeasured) = brep.curve_surface_findings(!collect);
            CheckRun {
                defects: defects.into_iter().map(Defect::Invalid).collect(),
                findings: if collect {
                    Findings::All
                } else {
                    Findings::First
                },
                unmeasured,
            }
        }
        BodyCheck::Watertight => {
            let ends = cache.ends(brep);
            first(brep.validate_watertight_with(ends))
        }
        BodyCheck::Precision if collect => all(brep.validate_precision_thorough()),
        BodyCheck::Precision => first(brep.validate_precision_fast()),
        BodyCheck::SelfIntersection => {
            let (found, untested) = brep.self_intersection_findings();
            unmeasured.extend(untested.into_iter().map(|(a, b)| EntityRef::FacePair(a, b)));
            with_unmeasured(
                found.err().into_iter().collect(),
                Findings::First,
                unmeasured,
            )
        }
        BodyCheck::RegionSense => {
            let defects = brep.region_sense_findings(&mut unmeasured);
            with_unmeasured(defects, Findings::All, unmeasured)
        }
        BodyCheck::GregoryFolds => first(brep.validate_gregory_self_intersection()),
        // Healing's detectors run in `healing_checks::run` before this.
        BodyCheck::LoopSimplicity
        | BodyCheck::ShortEdges
        | BodyCheck::MissingCurves
        | BodyCheck::SmallFaces
        | BodyCheck::SingularityEdges
        | BodyCheck::ParameterizationQuality
        | BodyCheck::SelfOverlappingParameterization
        | BodyCheck::PcurveDomain
        | BodyCheck::LostSeams
        | BodyCheck::LostSingularities
        | BodyCheck::ToleranceScale
        | BodyCheck::CoordinateArtifacts
        | BodyCheck::KnotDiscontinuities
        | BodyCheck::QualityProfile => all(Vec::new()),
    }
}
