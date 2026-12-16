use super::*;
use crate::error::ValidationError;
use crate::geometry::Point3;
use crate::healing::defects::run_all_checks;
use crate::healing::diagnostics::{DefectCategory, EntityRef, HealingReport, Severity};
use crate::healing::options::AnalysisOptions;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

fn healing(brep: &BRep) -> HealingReport {
    run_all_checks(brep, &AnalysisOptions::new(Tolerance::default()))
}

fn invalid(report: &HealingReport) -> Vec<&ValidationError> {
    report
        .iter()
        .filter_map(|r| r.defect.as_invalid())
        .collect()
}

#[test]
fn a_valid_cube_has_no_invalid_finding() {
    let brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let report = healing(&brep);
    assert!(invalid(&report).is_empty(), "{report}");
}

#[test]
fn healing_reads_a_broken_twin_typed_from_validation() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let he_handle = brep.half_edges.keys().next().unwrap();
    brep.half_edges[he_handle].clear_mate();
    let report = healing(&brep);
    // Reported on whichever half of the broken pair the check meets first.
    let twin = report
        .iter()
        .find(|r| {
            matches!(
                r.defect.as_invalid(),
                Some(ValidationError::BrokenTwin { .. })
            )
        })
        .unwrap_or_else(|| panic!("no BrokenTwin: {report}"));
    assert_eq!(twin.category(), DefectCategory::Topological);
    assert_eq!(
        twin.severity(),
        Severity::Critical,
        "corrupt links are critical"
    );
    assert!(matches!(twin.entities()[..], [EntityRef::HalfEdge(_)]));
}

#[test]
fn a_moved_vertex_is_read_with_its_measured_gap() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let v_handle = brep.vertices.keys().next().unwrap();
    brep.vertices[v_handle].position = Point3::new(999.0, 999.0, 999.0);
    let report = healing(&brep);
    let gap = report
        .iter()
        .find(|r| {
            matches!(
                r.defect.as_invalid(),
                Some(ValidationError::OpenLoop { .. } | ValidationError::ShellGap { .. })
            )
        })
        .unwrap_or_else(|| panic!("no gap: {report}"));
    assert!(gap.measured_value().is_some_and(|g| g > 100.0));
}

#[test]
fn a_broken_cycle_is_read_from_validation() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let he = brep.half_edges.keys().next().unwrap();
    brep.half_edges[he].next = he;
    let report = healing(&brep);
    assert!(
        invalid(&report)
            .iter()
            .any(|e| matches!(e, ValidationError::BrokenCycle { .. })),
        "{report}"
    );
}

#[test]
fn boundary_simplicity_on_valid_cube() {
    let brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let mut report = HealingReport::new();
    check_boundary_simplicity(&brep, &Tolerance::default(), &mut report);
    assert!(report.is_empty(), "{report}");
}

#[test]
fn boundary_simplicity_on_empty_brep() {
    let brep = BRep::new(Tolerance::default());
    let mut report = HealingReport::new();
    check_boundary_simplicity(&brep, &Tolerance::default(), &mut report);
    assert!(report.is_empty());
}
