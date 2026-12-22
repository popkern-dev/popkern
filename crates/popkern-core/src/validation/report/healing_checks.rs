//! Healing's detectors as checks of the `Healing` profile, filtered by
//! the request's categories (`healing::options::CheckSet`), each
//! returning typed quality findings.

use super::table::CheckRun;
use super::{BodyCheck, CheckProfile, CheckRequest, Defect, Findings, QualityDefect};
use crate::healing::defects::{
    containment, degenerate, geometric, import, parameterization, topological,
};
use crate::healing::options::{AnalysisOptions, CheckSet};
use crate::tolerance::Tolerance;
use crate::topology::BRep;

/// Which of healing's categories a check belongs to.
fn enabled(check: BodyCheck, set: &CheckSet, quality_tier: bool) -> bool {
    use BodyCheck as C;
    match check {
        C::EulerPoincare
        | C::TopologyReferences
        | C::HalfEdgePairing
        | C::HalfEdgeCycles
        | C::LoopJunctions
        | C::VertexConsistency
        | C::ManifoldEdges
        | C::VertexValence
        | C::RingMembership
        | C::RingOrder
        | C::Wedges
        | C::ShellCells
        | C::Regions
        | C::VertexLoops
        | C::FaceOrientation
        | C::LoopClosure
        | C::Watertight
        | C::LoopSimplicity => set.topological,
        C::SizeBox
        | C::WindingHonesty
        | C::InnerLoopWinding
        | C::PcurvePresence
        | C::LoopPeriodWinding
        | C::PcurveConsistency
        | C::CanonicalForward
        | C::CurveWindow
        | C::CurveSurface
        | C::Precision
        | C::SelfIntersection
        | C::RegionSense
        | C::GregoryFolds
        | C::ParameterizationQuality
        | C::SelfOverlappingParameterization
        | C::PcurveDomain => set.geometric,
        C::SurfacePresence
        | C::ShortEdges
        | C::MissingCurves
        | C::SmallFaces
        | C::SingularityEdges => set.degenerate,
        C::LostSeams
        | C::LostSingularities
        | C::ToleranceScale
        | C::CoordinateArtifacts
        | C::KnotDiscontinuities => set.import,
        C::QualityProfile => set.quality_profile && quality_tier,
    }
}

/// Whether `request` asks for `check`: always, outside the healing
/// profile; there, as its categories say.
pub(super) fn requested(check: BodyCheck, request: &CheckRequest) -> bool {
    if request.profile != CheckProfile::Healing {
        return true;
    }
    match &request.analysis {
        Some(options) => enabled(check, &options.checks, options.quality_tier.is_some()),
        None => enabled(check, &CheckSet::ALL, false),
    }
}

/// Run `check` if it is one of healing's detectors.
pub(super) fn run(brep: &BRep, check: BodyCheck, request: &CheckRequest) -> Option<CheckRun> {
    let default;
    let options: &AnalysisOptions = match &request.analysis {
        Some(options) => options,
        None => {
            default = AnalysisOptions::new(Tolerance::default());
            &default
        }
    };
    let tolerance = &options.tolerance;
    let mut found: Vec<QualityDefect> = Vec::new();
    match check {
        BodyCheck::LoopSimplicity => {
            topological::check_boundary_simplicity(brep, tolerance, &mut found)
        }
        BodyCheck::ShortEdges => {
            degenerate::check_small_edges(brep, tolerance.linear(), &mut found)
        }
        BodyCheck::MissingCurves => degenerate::check_missing_edge_geometry(brep, &mut found),
        BodyCheck::SmallFaces => degenerate::check_small_faces(brep, tolerance, &mut found),
        BodyCheck::SingularityEdges => {
            degenerate::check_zero_length_singularity_edges(brep, tolerance, &mut found);
        }
        BodyCheck::ParameterizationQuality => {
            geometric::check_parameterization_quality(brep, tolerance, &mut found);
        }
        BodyCheck::SelfOverlappingParameterization => {
            parameterization::check_self_overlapping_parameterization(brep, &mut found);
        }
        BodyCheck::PcurveDomain => containment::check_surface_containment(brep, &mut found),
        BodyCheck::LostSeams => import::check_lost_periodic_topology(brep, &mut found),
        BodyCheck::LostSingularities => import::check_lost_singularity_topology(brep, &mut found),
        BodyCheck::ToleranceScale => import::check_tolerance_mismatch(brep, tolerance, &mut found),
        BodyCheck::CoordinateArtifacts => {
            import::check_coordinate_artifacts(brep, tolerance, &mut found)
        }
        BodyCheck::KnotDiscontinuities => {
            import::check_representation_discontinuities(brep, &mut found);
        }
        BodyCheck::QualityProfile => {
            if let Some(tier) = options.quality_tier {
                crate::healing::quality::profile_defects(brep, tier, tolerance, &mut found);
            }
        }
        _ => return None,
    }
    Some(CheckRun {
        defects: found.into_iter().map(Defect::Quality).collect(),
        findings: Findings::All,
        unmeasured: Vec::new(),
    })
}
