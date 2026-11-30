use super::*;
use crate::merge::graph::{FaceRef, NodeSource, Operand};
use popkern_core::geometry::Point3;
use popkern_core::topology::{EdgeHandle, FaceHandle};
use slotmap::KeyData;

fn edge(i: u64) -> EdgeHandle {
    EdgeHandle::from(KeyData::from_ffi(i | (1 << 32)))
}

/// A face of A with a narrow neck: boundary edge E1 along y = 0 and edge
/// E2 beside it along y = 5e-5, both with the face on one side; a record
/// of the face with a face of B leaves E2 at x = 0.5 into the face, its
/// far end deep inside. With `on_e2` the record's node is a vertex of E2
/// (E2 split there); without it E2 passes by and the record dead-ends.
fn neck(on_e2: bool) -> (IntersectionGraph, usize) {
    let face = FaceRef {
        operand: Operand::A,
        face: FaceHandle::from(KeyData::from_ffi(1 | (1 << 32))),
    };
    let b_face = FaceHandle::from(KeyData::from_ffi(2 | (1 << 32)));
    let mut g = IntersectionGraph::new();
    let add = |g: &mut IntersectionGraph, a: usize, b: usize, src: EdgeSource| {
        let (f, _) = g.add_half_edge_pair(a, b, src, None);
        g.half_edges[f].face = Some(face);
    };
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let e1 = (
        g.add_node(p(0.0, 0.0), NodeSource::Intersection),
        g.add_node(p(1.0, 0.0), NodeSource::Intersection),
    );
    add(
        &mut g,
        e1.0,
        e1.1,
        EdgeSource::Original(Operand::A, edge(1)),
    );
    let e2 = (
        g.add_node(p(0.0, 5e-5), NodeSource::Intersection),
        g.add_node(p(1.0, 5e-5), NodeSource::Intersection),
    );
    let n = g.add_node(p(0.5, 5e-5), NodeSource::Intersection);
    if on_e2 {
        add(&mut g, e2.0, n, EdgeSource::Original(Operand::A, edge(2)));
        add(
            &mut g,
            n,
            e2.1,
            EdgeSource::Split {
                operand: Operand::A,
                original: edge(2),
            },
        );
    } else {
        add(
            &mut g,
            e2.0,
            e2.1,
            EdgeSource::Original(Operand::A, edge(2)),
        );
    }
    let far = g.add_node(p(0.5, 0.5), NodeSource::Intersection);
    let shared = EdgeSource::Shared {
        face_a: face.face,
        face_b: b_face,
        operands: [Operand::A, Operand::B],
    };
    add(&mut g, n, far, shared);
    (g, n)
}

/// Pieces of E1 (the edge across the neck) in the graph.
fn e1_pieces(g: &IntersectionGraph) -> usize {
    g.half_edges
        .iter()
        .enumerate()
        .filter(|(i, he)| {
            *i < he.twin
                && matches!(he.source, EdgeSource::Original(_, e) | EdgeSource::Split { original: e, .. } if e == edge(1))
        })
        .count()
}

/// A record ending on one boundary edge of a narrow neck is joined there:
/// the edge across the neck, 5e-5 away inside the completion's slop, is
/// not split at its end (scene 441, PK-1306). Negative control: the same
/// record dead-ending beside E2 (no vertex of E2 at its end) is completed
/// onto E1.
#[test]
fn a_record_ending_on_a_boundary_edge_is_not_pulled_across_a_neck() {
    let (mut g, _) = neck(true);
    complete_dead_end_cuts(&mut g, 1e-6, None);
    assert_eq!(e1_pieces(&g), 1, "E1 stays whole");
    let (mut g, n) = neck(false);
    complete_dead_end_cuts(&mut g, 1e-6, None);
    assert!(e1_pieces(&g) >= 2, "a dead end is completed");
    assert!(g.half_edges.iter().any(|he| he.origin == n
        && matches!(he.source, EdgeSource::Split { original, .. } if original == edge(1))
        || he.origin == n && matches!(he.source, EdgeSource::Original(_, e) if e == edge(1))));
}
