//! The tolerance policy.

use crate::tolerance::Tolerance;
use crate::topology::BRep;

#[test]
fn a_value_coarser_than_the_resolution_becomes_stamps() {
    let mut b = BRep::unit_cube().unwrap();
    let made = b.stamp_defaults_at(1e-3);
    assert_eq!(made, 8 + 12);
    assert!(b.vertices.values().all(|v| v.tolerance == Some(1e-3)));
    assert!(b.edges.values().all(|e| e.tolerance == Some(1e-3)));
    assert!(b.faces.values().all(|f| f.tolerance.is_none()));
}

#[test]
fn a_value_at_or_finer_than_the_resolution_stamps_nothing() {
    let r = crate::resolution::linear();
    for own in [r, 0.1 * r] {
        let mut b = BRep::unit_cube().unwrap();
        assert_eq!(b.stamp_defaults_at(own), 0);
        assert!(b.vertices.values().all(|v| v.tolerance.is_none()));
    }
}

/// A body stored with its own (retired, FD3) resolution coarser than the
/// kernel's loads with that value stamped on every entity that read it by
/// default, so none of its sloppiness is lost; one stored at the kernel's
/// loads unstamped. Fails if the stored-form load drops the value.
#[test]
fn a_body_stored_with_a_coarse_resolution_loads_stamped() {
    let cube = BRep::unit_cube().unwrap();
    let mut json: serde_json::Value = serde_json::to_value(&cube).unwrap();
    let stored = serde_json::to_value(Tolerance::default().with_linear(1e-3)).unwrap();
    json.as_object_mut()
        .unwrap()
        .insert("tolerance".into(), stored);
    let loaded: BRep = serde_json::from_value(json.clone()).unwrap();
    assert!(loaded.vertices.values().all(|v| v.tolerance == Some(1e-3)));
    assert!(loaded.edges.values().all(|e| e.tolerance == Some(1e-3)));
    let kernel = serde_json::to_value(Tolerance::default()).unwrap();
    json.as_object_mut()
        .unwrap()
        .insert("tolerance".into(), kernel);
    let loaded: BRep = serde_json::from_value(json).unwrap();
    assert!(loaded.vertices.values().all(|v| v.tolerance.is_none()));
}

#[test]
fn an_exact_body_settles_to_no_stamps() {
    let mut b = BRep::cylinder(1.0, 2.0).unwrap();
    let r = b.measure_and_settle();
    assert_eq!((r.edges_stamped, r.vertices_stamped), (0, 0), "{r:?}");
    assert!(b.tolerance_census().holds_contract());
}

#[test]
fn a_misfit_edge_grows_and_its_vertices_cover_its_tube() {
    let mut b = BRep::cylinder(1.0, 2.0).unwrap();
    let he = b
        .half_edges
        .iter()
        .find(|(_, h)| h.origin == b.half_edges[h.mate().unwrap_or_default()].origin)
        .map(|(he, _)| he)
        .unwrap();
    let pc = b.half_edges[he].pcurve.clone().unwrap();
    let l = Tolerance::default().linear();
    b.half_edges[he].pcurve = Some(pc.translated_uv(0.0, 20.0 * l));
    assert!(!b.tolerance_census().holds_contract());
    let edge = b.half_edges[he].edge;
    let mut touched = super::Touched::default();
    touched.edges.insert(edge);
    let r = b.settle_tolerances(&touched);
    assert_eq!(r.edges_stamped, 1, "{r:?}");
    assert!(r.vertices_stamped >= 1, "{r:?}");
    let t_e = b.edges[edge].tolerance.unwrap();
    assert!(
        (30.0 * l..31.0 * l).contains(&t_e),
        "margin 1.5 over 20 resolutions: {t_e}"
    );
    let c = b.tolerance_census();
    assert!(c.holds_contract(), "{c:?}");
}

#[test]
fn a_rebuilt_edge_returns_to_its_default() {
    let mut b = BRep::unit_cube().unwrap();
    let e = b.edges.keys().next().unwrap();
    b.edges[e].tolerance = Some(5e-5);
    let mut touched = super::Touched::default();
    touched.edges.insert(e);
    b.settle_tolerances(&touched);
    assert_eq!(
        b.edges[e].tolerance,
        Some(5e-5),
        "a touched stamp never shrinks"
    );
    let mut rebuilt = super::Touched::default();
    rebuilt.rebuilt.insert(e);
    b.settle_tolerances(&rebuilt);
    assert_eq!(b.edges[e].tolerance, None, "rebuilt exact: the default");
}

#[test]
fn untouched_entities_keep_their_stamps() {
    let mut b = BRep::unit_cube().unwrap();
    let mut keys = b.edges.keys();
    let (e1, e2) = (keys.next().unwrap(), keys.next().unwrap());
    b.edges[e2].tolerance = Some(3e-5);
    let mut touched = super::Touched::default();
    touched.edges.insert(e1);
    b.settle_tolerances(&touched);
    assert_eq!(b.edges[e2].tolerance, Some(3e-5));
}

#[test]
fn an_unwrap_that_leaves_a_fin_straying_gives_way_to_the_projection() {
    // Failing state: a lift that only improved a straying fin was kept
    // and the re-projection skipped (a closed edge's pcurve lifted onto
    // one seam side read 0.148 against 0.171; the seam use beside it
    // followed it and the face meshed its far cap as material). Here the
    // rim's image jumps a period mid-way and sits 0.05 off along the
    // axis: the lift removes the jump, not the offset.
    use crate::geometry::Point3;
    use crate::geometry::nurbs_curve::NurbsCurve;
    use crate::geometry::pcurve::Pcurve;
    use crate::geometry::surface::SurfaceGeometry;
    let mut b = BRep::cylinder(1.0, 2.0).unwrap();
    let he = b
        .half_edges
        .iter()
        .find(|(_, h)| {
            let closed = h.origin == b.half_edges[h.mate().unwrap_or_default()].origin;
            let face = b.loops[h.loop_].face;
            closed
                && matches!(
                    b.faces[face].surface.as_ref().map(|s| &s.geometry),
                    Some(SurfaceGeometry::Cylinder { .. })
                )
        })
        .map(|(he, _)| he)
        .unwrap();
    let pc = b.half_edges[he].pcurve.clone().unwrap();
    let (t0, t1) = pc.parameter_range();
    let (a, z) = (pc.point_at(t0), pc.point_at(t1));
    let turn = std::f64::consts::TAU * (z.x - a.x).signum();
    let control_points = (0..5)
        .map(|k| {
            let u = a.x + (z.x - a.x) * k as f64 / 4.0 - if k >= 2 { turn } else { 0.0 };
            Point3::new(u, a.y + 0.05, 0.0)
        })
        .collect();
    b.half_edges[he].pcurve = Some(Pcurve::from_nurbs(NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0],
        control_points,
        weights: vec![1.0; 5],
    }));
    let edge = b.half_edges[he].edge;
    assert!(b.edge_inconsistency(edge) > 0.5);
    let mut touched = super::Touched::default();
    touched.edges.insert(edge);
    let r = b.settle_tolerances(&touched);
    assert!(r.fins_rebuilt >= 1, "{r:?}");
    let d = b.edge_inconsistency(edge);
    assert!(d < 1e-6, "the projection cures the fin: {d}");
}

/// Rebuilding a fin changes that fin alone. The projection it is made by
/// works on the whole face and may draw the fins beside it on another turn
/// of the chart, a seam's two sides then lying on one line (a ball less a
/// rounded block read inside out: generated corpus SL-V 17032, PK-1428).
#[test]
fn rebuilding_a_fin_leaves_the_fins_beside_it() {
    use crate::geometry::pcurve::Pcurve;
    let bodies = [
        BRep::sphere(1.0),
        BRep::cylinder(1.0, 2.0),
        BRep::cone(1.0, 2.0),
        BRep::torus(2.0, 0.5),
    ];
    let mut moved = Vec::new();
    for (k, body) in bodies.into_iter().enumerate() {
        let body = body.unwrap();
        for h in body.half_edges.keys() {
            let mut b = body.clone();
            let Some(p) = b.half_edges[h].pcurve.as_ref() else {
                continue;
            };
            // Drawn with a bulge, so its image strays from the edge.
            let mut bulged = p.to_nurbs().elevate_degree();
            let n = bulged.control_points.len();
            for q in &mut bulged.control_points[1..n - 1] {
                q.x += 0.2;
                q.y += 0.2;
            }
            let mut stray = Pcurve::from_nurbs(bulged);
            (stray.t_start, stray.t_end) = (p.t_start, p.t_end);
            b.set_fin_pcurve(h, Some(stray));
            let before = b.clone();
            let edge = b.half_edges[h].edge;
            b.rebuild_straying_fins(edge, 1e-6);
            moved.extend(
                b.half_edges
                    .iter()
                    .filter(|(o, he)| *o != h && he.pcurve != before.half_edges[*o].pcurve)
                    .map(|(o, _)| (k, h, o)),
            );
        }
    }
    assert!(moved.is_empty(), "{} fins moved: {moved:?}", moved.len());
}
