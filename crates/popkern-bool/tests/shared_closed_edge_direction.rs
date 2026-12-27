//! Which way the fins of a closed edge past two run (PK-1424).
//!
//! A pipe standing on a rod's rim shares it: one closed edge of four
//! fins. Neither the ends (one vertex) nor the mate rule (two fins only)
//! tells a fin's way there; its pcurve does.

use popkern_bool::{BoolOperation, BoolOptions, NonManifoldPolicy, boolean, boolean_with_options};
use popkern_core::geometry::{CurveEval, SurfaceEval, Transform3};
use popkern_core::topology::{BRep, HalfEdgeHandle};

/// Each fin's image a quarter along its pcurve from its curve point the
/// way [`BRep::fin_curve_window`] walks.
fn quarter_gap(body: &BRep, fin: HalfEdgeHandle) -> f64 {
    let data = &body.half_edges[fin];
    let curve = body.edges[data.edge].curve.as_ref().unwrap();
    let (from, to) = body.fin_curve_window(fin).expect("a known direction");
    let surface = &body.faces[body.fin_face(fin).unwrap()].surface;
    let pcurve = data.pcurve.as_ref().unwrap();
    let (a, b) = pcurve.parameter_range();
    let uv = pcurve.point_at(a + 0.25 * (b - a));
    surface
        .as_ref()
        .unwrap()
        .geometry
        .point_at(uv.x, uv.y)
        .distance_to(&curve.geometry.point_at(from + 0.25 * (to - from)))
}

fn check(body: &BRep, what: &str) {
    let mut shared = 0;
    for edge in body.edges.keys() {
        let fins = body.radial_fins(edge);
        shared += usize::from(fins.len() > 2);
        for fin in fins {
            let gap = quarter_gap(body, fin);
            assert!(gap < 0.2, "{what}: {edge:?} {fin:?} off by {gap}");
        }
    }
    assert!(shared > 0, "{what}: no edge past two fins");
}

#[test]
fn a_ring_on_a_disc_keeps_each_fins_way_through_a_turn() {
    let at = |b: BRep, z| b.transform(&Transform3::translation(0.0, 0.0, z)).unwrap();
    let disc = at(BRep::cylinder(4.0, 1.0).unwrap(), -1.0);
    let ring = at(BRep::torus(2.0, 0.5).unwrap(), 0.5);
    let options = BoolOptions {
        non_manifold: NonManifoldPolicy::General,
        ..BoolOptions::default()
    };
    let body =
        boolean_with_options(BoolOperation::Union, disc, ring, &options).expect("a general body");
    check(&body, "as made");
    let turned = body
        .transform(&Transform3::rotation_x(0.7))
        .expect("turned");
    check(&turned, "turned");
}

/// Taken apart again, the two copies of the rim each keep a first fin
/// that runs their curve forward: with the undecided fins read as
/// forward, a copy could name a backward fin its first, its curve then
/// running against it.
#[test]
fn a_shared_rim_comes_apart_with_each_copys_first_fin_forward() {
    let at = |b: BRep, z| b.transform(&Transform3::translation(0.0, 0.0, z)).unwrap();
    let pipe = boolean(
        BoolOperation::Subtraction,
        at(BRep::cylinder(2.0, 1.0).unwrap(), 1.0),
        BRep::cylinder(1.0, 3.0).unwrap(),
    )
    .expect("a pipe");
    let mut body = BRep::cylinder(1.0, 1.0).unwrap();
    body.append_body(&pipe);
    let rims: Vec<_> = body
        .edges
        .iter()
        .filter(|(_, d)| {
            d.curve.as_ref().is_some_and(|c| {
                [0.0, 0.5].iter().all(|f| {
                    let p = c.geometry.point_at(c.t_start + f * (c.t_end - c.t_start));
                    (p.z - 1.0).abs() < 1e-9 && (p.x.hypot(p.y) - 1.0).abs() < 1e-9
                })
            })
        })
        .map(|(e, _)| e)
        .collect();
    let [a, b] = rims[..] else {
        panic!("one rim each: {rims:?}")
    };
    let vertex = |e| body.half_edges[body.edges[e].half_edge].origin;
    let (va, vb) = (vertex(a), vertex(b));
    body.glue_vertices(va, vb).expect("one vertex");
    let ring = body.glue_edges(a, b).expect("one rim").ring;
    assert_eq!(ring.len(), 4);
    let mut served = 0;
    for i in 0..4 {
        let run = [ring[i], ring[(i + 1) % 4]];
        let mut apart = body.clone();
        // A run of one solid's fins comes apart; one that would cut a
        // solid's boundary declines.
        let Ok(made) = apart.unglue_edge(a, &run) else {
            continue;
        };
        served += 1;
        for edge in [a, made] {
            for fin in apart.radial_fins(edge) {
                let gap = quarter_gap(&apart, fin);
                assert!(gap < 0.2, "run {i}: {edge:?} {fin:?} off by {gap}");
            }
        }
    }
    assert_eq!(served, 2);
}
