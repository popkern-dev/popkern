//! Which way each fin runs its edge's curve.

use super::*;
use crate::topology::EdgeHandle;

/// How far a station along `fin`'s pcurve lies from the point its curve
/// window (walked the way [`BRep::fin_along_curve`] says) puts there.
fn quarter_gap(body: &BRep, fin: HalfEdgeHandle) -> f64 {
    let data = &body.half_edges[fin];
    let curve = body.edges[data.edge].curve.as_ref().unwrap();
    let (from, to) = body.fin_curve_window(fin).expect("known");
    let face = body.fin_face(fin).unwrap();
    let surface = body.faces[face].surface.as_ref().unwrap();
    let pcurve = data.pcurve.as_ref().unwrap();
    let (a, b) = pcurve.parameter_range();
    let uv = pcurve.point_at(a + 0.25 * (b - a));
    surface
        .geometry
        .point_at(uv.x, uv.y)
        .distance_to(&curve.geometry.point_at(from + 0.25 * (to - from)))
}

/// Every edge of the primitives, closed rims among them: an edge's two
/// fins run opposite ways, each as its own pcurve does. (Comparing the
/// ends read both fins of a rim the same way, PK-1424.)
#[test]
fn an_edges_two_fins_run_opposite_ways() {
    let mut closed = 0;
    for body in [
        BRep::cylinder(1.0, 2.0).unwrap(),
        BRep::torus(3.0, 1.0).unwrap(),
        BRep::sphere(1.0).unwrap(),
        BRep::unit_cube().unwrap(),
    ] {
        for (edge, data) in &body.edges {
            let fins = body.radial_fins(edge);
            let ways: Vec<_> = fins
                .iter()
                .map(|&f| body.fin_along_curve(f).unwrap().known().unwrap())
                .collect();
            assert_eq!(ways.len(), 2);
            assert_ne!(ways[0], ways[1], "{edge:?}");
            for &f in &fins {
                assert!(quarter_gap(&body, f) < 1e-3, "{edge:?} {f:?}");
            }
            let first = data.half_edge;
            closed += usize::from(body.fin_end(first) == Some(body.half_edges[first].origin));
        }
    }
    assert!(closed >= 2, "{closed} closed edges");
}

/// An open edge whose curve runs against its first fin is read by its
/// ends; one shrunk to a point by its convention (drafted faces meeting
/// exactly at a rib's top declined there); an edge without a curve has no
/// answer.
#[test]
fn an_open_edge_is_read_by_its_ends_and_a_shrunk_one_by_convention() {
    let mut cube = BRep::unit_cube().unwrap();
    let edge: EdgeHandle = cube.edges.keys().next().unwrap();
    let first = cube.edges[edge].half_edge;
    let mate = cube.half_edges[first].mate().unwrap();
    assert_eq!(cube.fin_along_curve(first), Some(Answer::Known(true)));
    cube.edit_edge_curve(edge, |c| {
        let c = c.as_mut().unwrap();
        std::mem::swap(&mut c.t_start, &mut c.t_end);
    });
    assert_eq!(cube.fin_along_curve(first), Some(Answer::Known(false)));

    // A window of no length: both its ends are one point.
    cube.edit_edge_curve(edge, |c| {
        let c = c.as_mut().unwrap();
        c.t_end = c.t_start;
    });
    assert_eq!(cube.fin_along_curve(first), Some(Answer::Known(true)));
    assert_eq!(cube.fin_along_curve(mate), Some(Answer::Known(false)));
    cube.set_edge_curve(edge, None);
    assert_eq!(cube.fin_along_curve(first), None);
}

/// The lone fin of a closed edge whose first fin is gone, with no pcurve
/// to read, is undecided: not the first fin's way by default.
#[test]
fn an_orphaned_fin_of_a_closed_edge_is_undecided() {
    let mut body = BRep::cylinder(1.0, 1.0).unwrap();
    let (first, mate) = body
        .edges
        .values()
        .map(|e| e.half_edge)
        .find(|&f| body.fin_end(f) == Some(body.half_edges[f].origin))
        .and_then(|f| Some((f, body.half_edges[f].mate()?)))
        .expect("a rim");
    body.half_edges[first].clear_mate();
    body.half_edges[mate].clear_mate();
    body.set_fin_pcurve(mate, None);
    assert!(matches!(
        body.fin_along_curve(mate),
        Some(Answer::Undecided(UndecidedReason::EndsAlike { .. }))
    ));
    assert_eq!(body.fin_curve_window(mate), None);
}
