//! A feature's row says what was checked on the bodies it served, and a
//! defect found there is a warning row (FD2 S4).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::validation::CheckProfile;

use crate::FeatureTree;
use crate::feature::Feature;
use crate::feature_snapshot::SnapshotOrigin;
use crate::replay_report::RecordSource;

fn raw_body(snapshot: BRep) -> Feature {
    Feature::RawBody {
        snapshot: Box::new(snapshot),
        origin: SnapshotOrigin::Import {
            source: "test body".into(),
        },
    }
}

/// A cube whose first edge bulges 0.15 off its faces, ends in place: the
/// fast checks pass (the snapshot loads), the serving profile's check 9
/// does not.
fn bulged_cube() -> BRep {
    let mut b = BRep::unit_cube(Tolerance::default()).expect("cube");
    let edge = b.edges.keys().next().expect("edge");
    let h = b.edges[edge].half_edge;
    let twin = b.half_edges[h].mate().expect("twin");
    let (start, end) = (
        b.vertices[b.half_edges[h].origin].position,
        b.vertices[b.half_edges[twin].origin].position,
    );
    let s = 0.3 / 3f64.sqrt();
    let lifted = Point3::new(
        0.5 * (start.x + end.x) + s,
        0.5 * (start.y + end.y) + s,
        0.5 * (start.z + end.z) + s,
    );
    b.edges[edge].curve = Some(CurveOnEdge {
        geometry: CurveGeometry::Nurbs(popkern_core::geometry::NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: vec![start, lifted, end],
            weights: vec![1.0, 1.0, 1.0],
        }),
        t_start: 0.0,
        t_end: 1.0,
    });
    b
}

#[test]
fn a_served_feature_row_holds_the_serving_report_of_its_body() {
    let mut tree = FeatureTree::new();
    let id = tree.add_feature(
        raw_body(BRep::unit_cube(Tolerance::default()).expect("cube")),
        "",
    );
    let result = tree.replay(Tolerance::default()).expect("replay");
    let row = result.report.feature(id).expect("row");
    assert_eq!(row.checks.len(), 1, "one body touched");
    let report = &row.checks[0].1;
    assert!(report.covers(CheckProfile::Serving));
    assert!(report.clean_where_measured());
    assert!(result.report.is_clean(), "{:?}", result.report);
    let full = tree.check_final(CheckProfile::Full);
    assert!(full.iter().all(|(_, r)| r.clean_where_measured()));
}

#[test]
fn a_defect_on_a_served_body_is_a_warning_row_and_the_report_is_not_clean() {
    let mut tree = FeatureTree::new();
    let id = tree.add_feature(raw_body(bulged_cube()), "");
    let result = tree.replay(Tolerance::default()).expect("replay");
    let row = result.report.feature(id).expect("row");
    assert!(
        matches!(row.outcome, crate::ReplayOutcome::Served),
        "it still serves: report, do not decline"
    );
    let warnings: Vec<_> = row
        .warnings
        .iter()
        .filter(|w| w.source == RecordSource::Check)
        .collect();
    assert_eq!(warnings.len(), 1, "{:?}", row.warnings);
    assert!(
        warnings[0].message.contains("deviates from surface"),
        "{}",
        warnings[0].message
    );
    assert!(!result.report.is_clean());
}
