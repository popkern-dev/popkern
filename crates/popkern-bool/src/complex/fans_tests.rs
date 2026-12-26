use popkern_core::geometry::Point3;

use super::*;
use crate::complex::ids::EdgeId;

/// A face with two corners at a vertex, each closed off by a face of its own:
/// the corners in one loop, or in two.
fn two_wedges(one_loop: bool) -> (CellComplex, VertexId) {
    let mut c = CellComplex::new(1);
    let mut vertex = |x: f64, y: f64| c.add_vertex(Point3::new(x, y, 0.0), 1e-8, None);
    let (at, near, far) = (vertex(0.0, 0.0), vertex(1.0, 0.0), vertex(-1.0, 0.0));
    let mut edge = |a, b| c.add_edge(a, b, None, 1e-8, None);
    // Each wedge: in to the vertex, out of it, and (two loops) round.
    let (a_in, a_out) = (edge(near, at), edge(at, far));
    let (b_in, b_out) = (edge(far, at), edge(at, near));
    let (a_round, b_round) = (edge(far, near), edge(near, far));
    let uses = |edges: &[(EdgeId, bool)]| -> Vec<_> {
        edges
            .iter()
            .map(|&(e, forward)| (e, forward, None))
            .collect()
    };
    let wide = c.add_face(Vec::new(), true, Vec::new());
    if one_loop {
        let all = [(a_in, true), (a_out, true), (b_in, true), (b_out, true)];
        c.add_loop(wide, &uses(&all), true);
    } else {
        c.add_loop(
            wide,
            &uses(&[(a_in, true), (a_out, true), (a_round, true)]),
            true,
        );
        c.add_loop(
            wide,
            &uses(&[(b_in, true), (b_out, true), (b_round, true)]),
            false,
        );
    }
    for (inward, outward, round) in [(a_in, a_out, a_round), (b_in, b_out, b_round)] {
        let cap = c.add_face(Vec::new(), true, Vec::new());
        let back = [(outward, false), (inward, false), (round, false)];
        c.add_loop(cap, &uses(&back), true);
    }
    (c, at)
}

/// Two wedges of one loop are joined by edges alone, and here none does: the
/// faces touch themselves at the vertex. Recorded failing state: joined
/// through their face they read as one fan, and the touch went unreported
/// (corpus QL-V 7193). Two loops through one vertex are not yet one loop,
/// and their face joins them.
#[test]
fn two_wedges_of_one_loop_are_two_fans() {
    let (c, at) = two_wedges(true);
    assert_eq!(split_vertices(&c, &[true; 3]), vec![at]);
    let (c, _) = two_wedges(false);
    assert_eq!(split_vertices(&c, &[true; 3]), Vec::new());
}
