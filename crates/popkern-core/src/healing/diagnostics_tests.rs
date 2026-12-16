//! Tests for healing diagnostics: records built from typed defects (FD2
//! S2), their remedies from one table, the report's filters and summary,
//! and the location and display types.

use super::*;
use crate::error::ValidationError;
use crate::geometry::Point3;
use crate::topology::{EdgeHandle, HalfEdgeHandle};

fn short_edge(edge: EdgeHandle) -> DefectRecord {
    DefectRecord::new(QualityDefect::ShortEdge {
        edge,
        length: 0.01,
        min_length: 0.05,
    })
}

#[test]
fn a_record_reads_everything_from_its_defect() {
    let edge = EdgeHandle::default();
    let d = short_edge(edge);
    assert_eq!(d.category(), DefectCategory::Degenerate);
    assert_eq!(d.severity(), Severity::Warning);
    assert_eq!(d.measured_value(), Some(0.01));
    assert_eq!(d.threshold(), Some(0.05));
    assert!(matches!(d.entities()[..], [EntityRef::Edge(e)] if e == edge));
    let s = d.to_string();
    assert!(s.contains("warning") && s.contains("degenerate"), "{s}");
    assert!(s.contains("measured: 0.010000, threshold: 0.050000"), "{s}");
}

#[test]
fn a_record_without_a_threshold_has_no_measurement_suffix() {
    let d = DefectRecord::new(ValidationError::BrokenTwin {
        half_edge: HalfEdgeHandle::default(),
    });
    let s = d.to_string();
    assert!(s.contains("no valid twin"), "{s}");
    assert!(!s.contains("measured"), "{s}");
}

#[test]
fn each_kind_gets_the_remedy_of_its_kind() {
    let edge = EdgeHandle::default();
    assert_eq!(
        short_edge(edge).remediation.map(|r| r.action),
        Some(RemediationAction::RemoveEntity)
    );
    let deviation = DefectRecord::new(ValidationError::CurveSurfaceDeviation {
        edge,
        max_deviation: 0.1,
    });
    assert_eq!(
        deviation.remediation.map(|r| r.action),
        Some(RemediationAction::RecomputeEdgeCurve)
    );
    let twin = DefectRecord::new(ValidationError::BrokenTwin {
        half_edge: HalfEdgeHandle::default(),
    });
    assert!(
        twin.remediation.is_none(),
        "no automatic remedy for corruption"
    );
    assert!(!RemediationAction::RecomputePCurve.rationale().is_empty());
}

#[test]
fn a_detector_extends_a_report_with_records_and_their_remedies() {
    let mut report = HealingReport::new();
    report.extend([QualityDefect::MissingCurve {
        edge: EdgeHandle::default(),
    }]);
    assert_eq!(report.len(), 1);
    assert_eq!(
        report.defects()[0].remediation.map(|r| r.action),
        Some(RemediationAction::RecomputeEdgeCurve)
    );
    let defects = report.into_defects();
    assert_eq!(defects.len(), 1);
}

#[test]
fn severities_rank_corruption_critical_and_the_report_finds_the_worst() {
    let mut report = HealingReport::new();
    report.extend([QualityDefect::MissingCurve {
        edge: EdgeHandle::default(),
    }]);
    report.push(DefectRecord::new(ValidationError::BrokenCycle {
        half_edge: HalfEdgeHandle::default(),
        loop_: Default::default(),
    }));
    report.push(short_edge(EdgeHandle::default()));
    assert_eq!(report.worst_severity(), Some(Severity::Critical));
    let s = report.summary();
    assert_eq!((s.total, s.critical, s.warning, s.info), (3, 1, 1, 1));
    assert!(!report.is_clean());
}

#[test]
fn filters_find_an_entity_alone_in_a_pair_or_on_a_face() {
    let mut edges = slotmap::SlotMap::<EdgeHandle, ()>::with_key();
    let (e1, e2) = (edges.insert(()), edges.insert(()));
    let mut faces = slotmap::SlotMap::<crate::topology::FaceHandle, ()>::with_key();
    let (f1, f2) = (faces.insert(()), faces.insert(()));
    let mut vertices = slotmap::SlotMap::<crate::topology::VertexHandle, ()>::with_key();
    let v = vertices.insert(());
    let mut report = HealingReport::new();
    report.push(short_edge(e1));
    report.push(DefectRecord::new(ValidationError::SelfIntersection {
        face_a: f1,
        face_b: f2,
    }));
    report.extend([QualityDefect::NearOrigin {
        vertex: v,
        distance: 1e-9,
        threshold: 1e-6,
    }]);
    assert_eq!(report.for_edge(e1).len(), 1);
    assert!(report.for_edge(e2).is_empty());
    assert_eq!(report.for_face(f2).len(), 1, "a face in a pair");
    assert_eq!(report.for_vertex(v).len(), 1);
    assert_eq!(report.by_category(DefectCategory::Import).len(), 1);
    assert_eq!(report.by_severity(Severity::Warning).len(), 2);
}

#[test]
fn defect_locations_hold_their_place() {
    use crate::geometry::intersection::surface_subdivision::Aabb;
    let locations = [
        DefectLocation::Point(Point3::new(1.0, 2.0, 3.0)),
        DefectLocation::ParameterPoint { u: 0.5, v: 0.5 },
        DefectLocation::ParameterRegion {
            u_range: (0.0, 1.0),
            v_range: (0.0, 1.0),
        },
        DefectLocation::BoundingBox(Aabb {
            min: Point3::new(0.0, 0.0, 0.0),
            max: Point3::new(1.0, 1.0, 1.0),
        }),
    ];
    assert_eq!(locations.len(), 4);
}

#[test]
fn categories_and_severities_display() {
    assert_eq!(DefectCategory::Topological.to_string(), "topological");
    assert_eq!(DefectCategory::Geometric.to_string(), "geometric");
    assert_eq!(DefectCategory::Degenerate.to_string(), "degenerate");
    assert_eq!(DefectCategory::Tolerance.to_string(), "tolerance");
    assert_eq!(DefectCategory::Import.to_string(), "import");
    assert_eq!(Severity::Info.to_string(), "info");
    assert_eq!(Severity::Warning.to_string(), "warning");
    assert_eq!(Severity::Error.to_string(), "error");
    assert_eq!(Severity::Critical.to_string(), "critical");
}

#[test]
fn an_empty_report_summarises_to_zero() {
    let report = HealingReport::new();
    let s = report.summary();
    assert_eq!(
        (s.total, s.critical, s.error, s.warning, s.info),
        (0, 0, 0, 0, 0)
    );
    assert!(report.is_empty() && report.is_clean());
    assert_eq!(
        report.to_string(),
        "Healing report: 0 defects (0 critical, 0 error, 0 warning, 0 info)"
    );
}
