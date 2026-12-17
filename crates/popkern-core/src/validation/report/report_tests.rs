//! The check table against the methods it replaced, the report's three
//! answers (not checked, checked clean, found or left out), its skips,
//! and the kept report's digest.

use super::methods_before_table as before;
use super::run::skip_reason;
use super::*;
use crate::geometry::Point3;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

fn cube() -> BRep {
    BRep::unit_cube(Tolerance::default()).unwrap_or_else(|e| panic!("cube: {e:?}"))
}

/// Valid bodies of each constructor, and bodies broken to fail checks
/// of every stage (structure, cells, geometry, precision).
fn bodies() -> Vec<(&'static str, BRep)> {
    let t = Tolerance::default();
    let ok = |name, b: Result<BRep, crate::error::CoreError>| {
        (name, b.unwrap_or_else(|e| panic!("{name}: {e:?}")))
    };
    let mut out = vec![
        ok("cube", BRep::unit_cube(t)),
        ok("cylinder", BRep::cylinder(1.0, 2.0, t)),
        ok("cone", BRep::cone(1.0, 2.0, t)),
        ok("sphere", BRep::sphere(1.5, t)),
        ok("pyramid", BRep::square_pyramid(2.0, 1.0, t)),
        ok("empty", Ok(BRep::new(t))),
    ];
    // A coedge's origin flipped: vertex consistency.
    let mut b = cube();
    let he = b.half_edges.keys().next().unwrap_or_default();
    let twin = b.half_edges[he].mate().unwrap_or_default();
    b.half_edges[he].origin = b.half_edges[twin].origin;
    out.push(("flipped coedge", b));
    // A loop permuted: junctions jump though the cycle closes.
    let mut b = cube();
    let f = b.faces.keys().next().unwrap_or_default();
    let a = b.loops[b.faces[f].outer_loop].half_edge;
    let (hb, hc) = (
        b.half_edges[a].next,
        b.half_edges[b.half_edges[a].next].next,
    );
    let hd = b.half_edges[hc].next;
    b.half_edges[a].next = hc;
    b.half_edges[hc].next = hb;
    b.half_edges[hb].next = hd;
    out.push(("permuted loop", b));
    // A half-edge removed: twins and cycles break.
    let mut b = cube();
    let e = b.edges.keys().next().unwrap_or_default();
    let h = b.edges[e].half_edge;
    b.half_edges.remove(h);
    out.push(("dangling edge", b));
    // A surface's orientation flipped: winding dishonest.
    let mut b = cube();
    if let Some(s) = b.faces.values_mut().next().and_then(|f| f.surface.as_mut()) {
        s.orientation = !s.orientation;
    }
    out.push(("flipped surface", b));
    // A vertex moved: loops open, the shell gaps, curves leave surfaces.
    let mut b = cube();
    if let Some(v) = b.vertices.values_mut().next() {
        v.position = Point3::new(9.0, 9.0, 9.0);
    }
    out.push(("moved vertex", b));
    // An orphan vertex: the reference check.
    let mut b = cube();
    b.vertices.insert(crate::topology::Vertex {
        position: Point3::new(0.5, 0.5, 0.5),
        outgoing: Default::default(),
        name: None,
        tolerance: None,
    });
    out.push(("orphan vertex", b));
    // An edge tolerance past the imprecision bound: precision.
    let mut b = cube();
    let bound = b.max_imprecision;
    for e in b.edges.values_mut().take(3) {
        e.tolerance = Some(bound * 10.0);
    }
    out.push(("loose edges", b));
    // An edge bulged off its faces, ends in place: check 9 alone.
    let mut b = cube();
    let e = b.edges.keys().next().unwrap_or_default();
    bulge_edge(&mut b, e, 0.3);
    out.push(("bulged edge", b));
    // The bulge and loose tolerances on other edges: precision and
    // check 9 both fail with loops closed, so their order decides the
    // first error of the serving profile.
    let mut b = cube();
    let mut edges = b.edges.keys();
    let bulged = edges.next().unwrap_or_default();
    let loose: Vec<_> = edges.take(2).collect();
    bulge_edge(&mut b, bulged, 0.3);
    let bound = b.max_imprecision;
    for e in loose {
        b.edges[e].tolerance = Some(bound * 10.0);
    }
    out.push(("bulged and loose", b));
    // Pcurves stripped from a face: pcurve presence.
    let mut b = cube();
    let f = b.faces.keys().next().unwrap_or_default();
    let start = b.loops[b.faces[f].outer_loop].half_edge;
    let mut h = start;
    loop {
        b.half_edges[h].pcurve = None;
        h = b.half_edges[h].next;
        if h == start {
            break;
        }
    }
    out.push(("no pcurves", b));
    out
}

/// Replace `edge`'s curve with a quadratic lifted `bulge` off its chord
/// along (1,1,1)/√3, off every face plane of the cube, its ends in place
/// (as `curve_surface_tests.rs` does).
fn bulge_edge(b: &mut BRep, edge: crate::topology::EdgeHandle, bulge: f64) {
    use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
    let h = b.edges[edge].half_edge;
    let start = b.vertices[b.half_edges[h].origin].position;
    let twin = b.half_edges[h].mate().unwrap_or_default();
    let end = b.vertices[b.half_edges[twin].origin].position;
    let s = bulge / 3.0_f64.sqrt();
    let lifted = Point3::new(
        0.5 * (start.x + end.x) + s,
        0.5 * (start.y + end.y) + s,
        0.5 * (start.z + end.z) + s,
    );
    b.edges[edge].curve = Some(CurveOnEdge {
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

fn render<E: std::fmt::Debug>(errors: &[E]) -> String {
    format!("{errors:?}")
}

#[test]
fn every_profile_returns_what_its_old_method_returned() {
    for (name, b) in bodies() {
        assert_eq!(
            format!("{:?}", b.validate()),
            format!("{:?}", before::validate(&b)),
            "validate: {name}"
        );
        assert_eq!(
            render(&b.validate_collect_structural()),
            render(&before::validate_collect_structural(&b)),
            "structural: {name}"
        );
        assert_eq!(
            render(&b.validate_collect_fast()),
            render(&before::validate_collect_fast(&b)),
            "collect fast: {name}"
        );
        assert_eq!(
            render(&b.validate_all()),
            render(&before::validate_all(&b)),
            "all: {name}"
        );
        // Part's serving gate: validate(), then check 9's first finding.
        let old_serving = before::validate(&b).and_then(|()| b.validate_curve_surface());
        let new_serving = b.check_profile(CheckProfile::Serving).into_first_error();
        assert_eq!(
            format!("{:?}", old_serving.err()),
            format!("{new_serving:?}"),
            "serving: {name}"
        );
    }
}

#[test]
fn the_fixture_set_fails_checks_of_every_stage() {
    // The equivalence above means something only if the bodies fail
    // checks across the table, not just the first.
    let failed: std::collections::BTreeSet<BodyCheck> = bodies()
        .iter()
        .flat_map(|(_, b)| {
            b.check_profile(CheckProfile::Full)
                .outcomes()
                .iter()
                .filter(|(_, o)| o.failed())
                .map(|(c, _)| *c)
                .collect::<Vec<_>>()
        })
        .collect();
    for check in [
        BodyCheck::TopologyReferences,
        BodyCheck::HalfEdgePairing,
        BodyCheck::VertexConsistency,
        BodyCheck::LoopJunctions,
        BodyCheck::WindingHonesty,
        BodyCheck::PcurvePresence,
        BodyCheck::LoopClosure,
        BodyCheck::Watertight,
        BodyCheck::Precision,
        BodyCheck::CurveSurface,
    ] {
        assert!(failed.contains(&check), "{check:?} never fails: {failed:?}");
    }
}

#[test]
fn not_checked_checked_clean_and_checked_with_skips_are_three_answers() {
    // A body built by hand is not checked; one a constructor returns is
    // (every entry point keeps its report, S3).
    assert!(BRep::new(Tolerance::default()).check_report().is_none());
    let mut b = cube();
    assert!(
        b.check_report()
            .is_some_and(|r| r.covers(CheckProfile::Serving))
    );
    let fast = b
        .check_and_keep(&CheckRequest::new(CheckProfile::Fast))
        .clone();
    assert!(fast.clean_where_measured());
    let skipped: Vec<_> = fast.skipped().map(|(c, _)| c).collect();
    // 44 checks in the table, 11 in the fast profile.
    assert_eq!(skipped.len(), 33, "{skipped:?}");
    assert!(skipped.contains(&BodyCheck::CurveSurface));
    assert!(skipped.contains(&BodyCheck::SelfIntersection));
    assert!(!fast.covers(CheckProfile::Full));
    let full = b.check_profile(CheckProfile::Full);
    assert!(full.checked_clean());
    // Only the healing profile's own detectors lie outside `Full`.
    assert_eq!(full.skipped().count(), 14);
    assert!(
        full.skipped()
            .all(|(_, reason)| reason == SkipReason::NotInProfile)
    );
    assert!(full.covers(CheckProfile::Fast) && full.covers(CheckProfile::Serving));
}

#[test]
fn a_fast_profile_names_the_failure_it_stopped_at() {
    let (_, b) = bodies()
        .into_iter()
        .find(|(n, _)| *n == "permuted loop")
        .unwrap_or_else(|| panic!("fixture"));
    let r = b.check_profile(CheckProfile::Fast);
    assert!(matches!(
        r.outcome(BodyCheck::LoopJunctions),
        Some(CheckOutcome::Failed {
            findings: Findings::First,
            ..
        })
    ));
    assert!(matches!(
        r.outcome(BodyCheck::Precision),
        Some(CheckOutcome::Skipped(SkipReason::StoppedAtFailure {
            failed: BodyCheck::LoopJunctions
        }))
    ));
    assert!(!r.covers(CheckProfile::Fast));
}

#[test]
fn self_intersection_waits_for_a_sound_body_and_region_sense_for_no_crossing() {
    let (_, b) = bodies()
        .into_iter()
        .find(|(n, _)| *n == "moved vertex")
        .unwrap_or_else(|| panic!("fixture"));
    let r = b.check_profile(CheckProfile::Full);
    assert!(matches!(
        r.outcome(BodyCheck::SelfIntersection),
        Some(CheckOutcome::Skipped(SkipReason::PreconditionFailed { .. }))
    ));
    // Skipped for its own precondition, it found no crossing: region
    // sense runs, as `validate_all` always ran it.
    assert!(
        r.outcome(BodyCheck::RegionSense)
            .is_some_and(CheckOutcome::ran)
    );
    // A crossing found skips region sense.
    let crossed = [(
        BodyCheck::SelfIntersection,
        CheckOutcome::Failed {
            defects: Vec::new(),
            findings: Findings::First,
            unmeasured: Vec::new(),
        },
    )];
    assert_eq!(
        skip_reason(BodyCheck::RegionSense, CheckProfile::Full, None, &crossed),
        Some(SkipReason::PreconditionFailed {
            needs: BodyCheck::SelfIntersection
        })
    );
}

#[test]
fn a_face_without_a_surface_is_invalid_and_unmeasured_by_the_checks_reading_it() {
    let mut b = cube();
    let f = b.faces.keys().next().unwrap_or_default();
    b.faces[f].surface = None;
    let r = b.check_profile(CheckProfile::Full);
    // A face's geometry is its surface: the face is invalid (FD2 S2),
    // and every check reading surfaces names it unmeasured besides.
    assert!(matches!(
        r.errors()[..],
        [crate::error::ValidationError::MissingSurface { face }] if face == f
    ));
    assert!(!r.checked_clean());
    assert!(matches!(
        r.outcome(BodyCheck::FaceOrientation),
        Some(CheckOutcome::PassedWhereMeasured { unmeasured }) if unmeasured == &vec![EntityRef::Face(f)]
    ));
    let on_face: Vec<_> = r
        .unmeasured()
        .filter(|(c, e)| {
            *c == BodyCheck::CurveSurface && matches!(e, EntityRef::EdgeOnFace(_, g) if *g == f)
        })
        .collect();
    assert_eq!(
        on_face.len(),
        4,
        "check 9 names each edge of the face it could not measure on"
    );
}

#[test]
fn a_topology_only_body_reports_its_geometric_checks_unmeasured() {
    // A cube built by Euler operators alone: no curves, surfaces or
    // pcurves.
    let mut b = BRep::new(Tolerance::default());
    let mvfs = b
        .mvfs(Point3::new(0.0, 0.0, 0.0))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let m1 = b
        .mev_at_vertex(mvfs.vertex, mvfs.loop_, Point3::new(1.0, 0.0, 0.0))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let m2 = b
        .mev(m1.half_edge_twin, Point3::new(1.0, 1.0, 0.0))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let m3 = b
        .mev(m2.half_edge_twin, Point3::new(0.0, 1.0, 0.0))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let mef = b
        .mef(m3.half_edge_twin, m1.half_edge)
        .unwrap_or_else(|e| panic!("{e:?}"));
    b.extrude(
        mef.face,
        crate::geometry::Vec3::new(0.0, 0.0, 1.0),
        1.0,
        None,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let r = b.check_profile(CheckProfile::Full);
    assert!(
        r.errors()
            .iter()
            .all(|e| matches!(e, crate::error::ValidationError::MissingSurface { .. })),
        "invalid only for its faces without surfaces"
    );
    assert!(!r.checked_clean());
    for check in [
        BodyCheck::FaceOrientation,
        BodyCheck::LoopClosure,
        BodyCheck::CurveSurface,
        BodyCheck::Watertight,
    ] {
        assert!(
            matches!(
                r.outcome(check),
                Some(CheckOutcome::PassedWhereMeasured { .. })
            ),
            "{check:?}: {:?}",
            r.outcome(check)
        );
    }
    // A failed check stops the self-intersection check (its
    // precondition): here, the surfaces missing.
    assert!(matches!(
        r.outcome(BodyCheck::SelfIntersection),
        Some(CheckOutcome::Skipped(SkipReason::PreconditionFailed {
            needs: BodyCheck::SurfacePresence
        }))
    ));
    for check in [
        BodyCheck::EulerPoincare,
        BodyCheck::HalfEdgePairing,
        BodyCheck::Precision,
    ] {
        assert!(
            matches!(r.outcome(check), Some(CheckOutcome::Passed)),
            "{check:?}"
        );
    }
}
