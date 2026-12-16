//! Defect detection for BRep models.
//!
//! Runs the check table's healing profile (`validation::report`):
//! validation's checks and the detectors in these submodules, each a
//! typed finding ([`crate::healing::diagnostics::Defect`]), producing a
//! [`HealingReport`]. Categories are enabled or disabled via
//! [`AnalysisOptions`].

pub mod containment;
pub mod degenerate;
pub mod geometric;
pub mod import;
pub mod parameterization;
pub mod topological;

use crate::healing::diagnostics::{DefectRecord, HealingReport};
use crate::healing::options::AnalysisOptions;
use crate::topology::BRep;
use crate::validation::report::CheckRequest;

/// Run all enabled defect checks on a BRep: the check table's healing
/// profile (validation's checks and healing's own detectors, filtered by
/// `options.checks`), each finding typed, with its remedy attached. One
/// authority for what is wrong with a body (FD2 S2).
pub fn run_all_checks(brep: &BRep, options: &AnalysisOptions) -> HealingReport {
    let request = CheckRequest::healing(options.clone());
    let mut report = HealingReport::new();
    for defect in brep.check(&request).defects() {
        report.push(DefectRecord::new(defect.clone()));
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::healing::options::AnalysisOptions;
    use crate::tolerance::Tolerance;
    use crate::topology::BRep;

    /// Healing judges an edge on its faces by validation's check 9, the
    /// edge's stamped tolerance under the tolerance contract. Its own
    /// copy measured against the body's linear tolerance, so an edge
    /// within its stamp read as a defect (the recorded failing state:
    /// the copy's measurement, still in `healing::deviation`, exceeds
    /// the linear tolerance on this body).
    #[test]
    fn an_edge_within_its_stamp_is_no_curve_surface_defect() {
        use crate::geometry::Point3;
        use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
        let tol = Tolerance::default();
        let mut brep = BRep::unit_cube(tol).unwrap();
        let edge = brep.edges.keys().next().unwrap();
        let h = brep.edges[edge].half_edge;
        let twin = brep.half_edges[h].mate().unwrap();
        let (va, vb) = (brep.half_edges[h].origin, brep.half_edges[twin].origin);
        let (a, b) = (brep.vertices[va].position, brep.vertices[vb].position);
        let lift = 2e-5 / 3f64.sqrt();
        let mid = Point3::new(
            0.5 * (a.x + b.x) + lift,
            0.5 * (a.y + b.y) + lift,
            0.5 * (a.z + b.z) + lift,
        );
        brep.edges[edge].curve = Some(CurveOnEdge {
            geometry: CurveGeometry::Nurbs(crate::geometry::NurbsCurve {
                degree: 2,
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                control_points: vec![a, mid, b],
                weights: vec![1.0, 1.0, 1.0],
            }),
            t_start: 0.0,
            t_end: 1.0,
        });
        brep.edges[edge].tolerance = Some(5e-5);
        brep.vertices[va].tolerance = Some(5e-5);
        brep.vertices[vb].tolerance = Some(5e-5);
        let face = brep.loops[brep.half_edges[h].loop_].face;
        let surface = &brep.faces[face].surface.as_ref().unwrap().geometry;
        let curve = &brep.edges[edge].curve.as_ref().unwrap().geometry;
        let copy =
            crate::healing::deviation::edge_surface_deviation(curve, (0.0, 1.0), surface, 16);
        assert!(
            copy.max_deviation > tol.linear(),
            "the old copy would flag it"
        );
        assert!(
            brep.validate_curve_surface_all().is_empty(),
            "within its stamp"
        );
        let report = run_all_checks(&brep, &AnalysisOptions::new(tol));
        assert!(
            !report.iter().any(|r| matches!(
                r.defect.as_invalid(),
                Some(crate::error::ValidationError::CurveSurfaceDeviation { .. })
            )),
            "{report}"
        );
    }

    #[test]
    fn run_all_checks_on_valid_cube_returns_empty_report() {
        let brep = BRep::unit_cube(Tolerance::default()).unwrap();
        let options = AnalysisOptions::new(Tolerance::default());
        let report = run_all_checks(&brep, &options);
        assert!(
            report.is_empty(),
            "Valid unit cube should produce no defects, got {} defects",
            report.len()
        );
    }

    #[test]
    fn run_all_checks_respects_disabled_categories() {
        use crate::healing::options::CheckSet;

        let brep = BRep::unit_cube(Tolerance::default()).unwrap();
        let options = AnalysisOptions {
            checks: CheckSet {
                topological: false,
                geometric: false,
                degenerate: false,
                import: false,
                continuity: false,
                quality_profile: false,
            },
            ..AnalysisOptions::new(Tolerance::default())
        };
        let report = run_all_checks(&brep, &options);
        assert!(
            report.is_empty(),
            "All checks disabled should produce no defects"
        );
    }

    #[test]
    fn run_all_checks_on_empty_brep() {
        let brep = BRep::new(Tolerance::default());
        let options = AnalysisOptions::new(Tolerance::default());
        let report = run_all_checks(&brep, &options);
        // An empty BRep has no entities, so no defects.
        assert!(report.is_empty());
    }
}
