//! Tests for check 9 (curve-surface consistency), including the
//! PK-235 collect-all contract: every failing edge is reported with
//! its own per-edge worst deviation.

use crate::error::ValidationError;
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle};

fn make_cube() -> BRep {
    let mut brep = BRep::new(Tolerance::default());
    let mvfs = brep.mvfs(Point3::new(0.0, 0.0, 0.0)).unwrap();
    let mev1 = brep
        .mev_at_vertex(mvfs.vertex, mvfs.loop_, Point3::new(1.0, 0.0, 0.0))
        .unwrap();
    let mev2 = brep
        .mev(mev1.half_edge_twin, Point3::new(1.0, 1.0, 0.0))
        .unwrap();
    let mev3 = brep
        .mev(mev2.half_edge_twin, Point3::new(0.0, 1.0, 0.0))
        .unwrap();
    let mef = brep.mef(mev3.half_edge_twin, mev1.half_edge).unwrap();
    brep.extrude(mef.face, Vec3::new(0.0, 0.0, 1.0), 1.0, None)
        .unwrap();
    brep
}

/// Replace `edge`'s curve with a quadratic whose mid control point is
/// lifted `bulge` off the chord along (1,1,1)/√3 — off every cube
/// face plane by construction.
fn bulge_edge(brep: &mut BRep, edge: EdgeHandle, bulge: f64) {
    let half_edge = brep.edges[edge].half_edge;
    let start = brep.vertices[brep.half_edges[half_edge].origin].position;
    let twin = brep.half_edges[half_edge].mate().unwrap_or_default();
    let end = brep.vertices[brep.half_edges[twin].origin].position;
    let s = bulge / 3.0_f64.sqrt();
    let lifted = Point3::new(
        0.5 * (start.x + end.x) + s,
        0.5 * (start.y + end.y) + s,
        0.5 * (start.z + end.z) + s,
    );
    brep.edges[edge].curve = Some(CurveOnEdge {
        geometry: CurveGeometry::Nurbs(crate::geometry::NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: vec![start, lifted, end],
            weights: vec![1.0, 1.0, 1.0],
        }),
        t_start: 0.0,
        t_end: 1.0,
    });
}

#[test]
fn topology_only_cube_passes_curve_surface() {
    let brep = make_cube();
    assert!(brep.validate_curve_surface().is_ok());
    assert!(brep.validate_curve_surface_all().is_empty());
}

#[test]
fn geometric_cube_passes_curve_surface() {
    let brep = BRep::unit_cube(Tolerance::default()).unwrap();
    assert!(brep.validate_curve_surface().is_ok());
    assert!(brep.validate_curve_surface_all().is_empty());
}

#[test]
fn off_surface_edge_curve_is_rejected() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let edge = brep.edges.keys().next().unwrap();
    bulge_edge(&mut brep, edge, 0.3 * 3.0_f64.sqrt());
    assert!(
        brep.validate_curve_surface().is_err(),
        "an edge curve bulging off its face planes must fail check 9"
    );
}

/// PK-235 — the collect-all form reports EVERY failing edge, each
/// with its own per-edge worst deviation. The early-exit form once
/// fed `validate_all`, which capped the report at one error carrying
/// the first-found (not worst) deviation.
#[test]
fn collect_all_reports_every_failing_edge_with_its_own_worst() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let edges: Vec<EdgeHandle> = brep.edges.keys().take(2).collect();
    let bulge_small = 0.05;
    let bulge_large = 0.2;
    bulge_edge(&mut brep, edges[0], bulge_small);
    bulge_edge(&mut brep, edges[1], bulge_large);

    let errors = brep.validate_curve_surface_all();
    assert_eq!(
        errors.len(),
        2,
        "both broken edges must be reported; got {errors:?}"
    );
    let mut by_edge = std::collections::BTreeMap::new();
    for err in &errors {
        let ValidationError::CurveSurfaceDeviation {
            edge,
            max_deviation,
        } = err
        else {
            panic!("unexpected error kind from check 9: {err:?}");
        };
        by_edge.insert(*edge, *max_deviation);
    }
    let d_small = by_edge[&edges[0]];
    let d_large = by_edge[&edges[1]];
    // Per-edge worst: the larger bulge must report the larger
    // deviation, and each must be within its own bulge magnitude
    // (the deviation is at most the mid-CP lift).
    assert!(
        d_large > d_small,
        "per-edge worst deviations must be independent: small={d_small:.3e} large={d_large:.3e}"
    );
    assert!(
        d_small > 0.5 * bulge_small * 0.5 && d_small <= bulge_small,
        "small-bulge deviation out of range: {d_small:.3e}"
    );
    assert!(
        d_large > 0.5 * bulge_large * 0.5 && d_large <= bulge_large,
        "large-bulge deviation out of range: {d_large:.3e}"
    );

    // The early-exit form still reports exactly one of them.
    assert!(brep.validate_curve_surface().is_err());

    // validate_all carries the full set (both edges present).
    let all = brep.validate_all();
    let csd_count = all
        .iter()
        .filter(|e| matches!(e, ValidationError::CurveSurfaceDeviation { .. }))
        .count();
    assert_eq!(
        csd_count, 2,
        "validate_all must surface every failing edge; got {all:?}"
    );
}

/// The memo answers a pairing it measured on its surface, and never one
/// whose content changed: a bulged edge is measured and fails although
/// the cube's pairings were remembered (FD2 S3, `curve_surface_memo`).
#[test]
fn the_memo_answers_known_pairings_and_never_a_changed_one() {
    let brep = BRep::unit_cube(Tolerance::default()).unwrap();
    crate::validation::clear_curve_surface_memo();
    let (hits0, stored0) = crate::validation::curve_surface_memo_stats();
    assert!(brep.validate_curve_surface_all().is_empty());
    let (hits1, stored1) = crate::validation::curve_surface_memo_stats();
    assert!(stored1 > stored0, "the cube's pairings are remembered");
    assert!(brep.validate_curve_surface_all().is_empty());
    let (hits2, _) = crate::validation::curve_surface_memo_stats();
    assert!(
        hits2 >= hits1 + 24 && hits1 == hits0,
        "the second check is answered"
    );
    let mut bulged = brep.clone();
    let edge = bulged.edges.keys().next().unwrap();
    bulge_edge(&mut bulged, edge, 0.3 * 3.0_f64.sqrt());
    let errors = bulged.validate_curve_surface_all();
    assert!(
        matches!(errors[..], [ValidationError::CurveSurfaceDeviation { edge: e, .. }] if e == edge),
        "{errors:?}"
    );
    assert_eq!(
        bulged.validate_curve_surface_all().len(),
        1,
        "a deviation is measured again, never remembered"
    );
}

/// A pairing found off its surface is never remembered, though its
/// edge's other side already deviated as far: the bulge lies off both
/// cube faces by the same distance, and the collect-all check once
/// recorded the second side as on its surface (the edge's worst did not
/// grow), so a later body holding that curve on that surface alone
/// passed unmeasured (S6 corpus, a cone edge 1.066e-6 off two faces).
#[test]
fn a_side_deviating_no_further_than_its_mate_is_not_remembered() {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let edge = brep.edges.keys().next().unwrap();
    bulge_edge(&mut brep, edge, 0.3 * 3.0_f64.sqrt());
    crate::validation::clear_curve_surface_memo();
    let errors = brep.validate_curve_surface_all();
    assert_eq!(errors.len(), 1, "{errors:?}");
    for side in [
        brep.edges[edge].half_edge,
        brep.half_edges[brep.edges[edge].half_edge].mate().unwrap(),
    ] {
        // Only `side`'s face keeps its surface: the other is unmeasured.
        let mut one = brep.clone();
        let other = if side == brep.edges[edge].half_edge {
            brep.half_edges[side].mate().unwrap()
        } else {
            brep.edges[edge].half_edge
        };
        let other_face = one.loops[one.half_edges[other].loop_].face;
        one.set_face_surface(other_face, None);
        assert!(
            matches!(one.validate_curve_surface(), Err(ValidationError::CurveSurfaceDeviation { edge: e, .. }) if e == edge),
            "the deviation on side {side:?} is measured again"
        );
    }
}
