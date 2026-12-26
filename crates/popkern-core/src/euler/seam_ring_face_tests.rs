//! A face bounded by rings alone gets the seam the kernel's own has.
//!
//! Recorded failing state: 161 of the 196 halvings of imported parts with
//! such a face were declined before the seam was added (PK-1468).

use crate::geometry::Point3;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle, FaceHandle};

fn seam_of(b: &BRep) -> (EdgeHandle, FaceHandle) {
    let face_of = |h| b.loops[b.half_edges[h].loop_].face;
    b.edges
        .iter()
        .find_map(|(e, d)| {
            let mate = b.half_edges[d.half_edge].mate()?;
            let face = face_of(d.half_edge);
            (face == face_of(mate)).then_some((e, face))
        })
        .expect("a seam")
}

/// `body` with its seam's ring kept and the seam gone.
fn unseamed(mut body: BRep) -> (BRep, FaceHandle) {
    let (seam, face) = seam_of(&body);
    body.kemr(body.edges[seam].half_edge).expect("kemr");
    (body, face)
}

#[test]
fn a_tube_wall_between_two_rims_gets_its_ruling() {
    let whole = BRep::cylinder(0.5, 2.0).unwrap();
    let (mut b, face) = unseamed(whole.clone());
    assert!(b.is_ring_face(face));
    let seam = b.seam_ring_face(face, &Tolerance::default()).unwrap();
    b.validate().unwrap();
    let found = b.validate_all();
    assert!(found.is_empty(), "{found:?}");
    let count = |b: &BRep| (b.vertices.len(), b.edges.len(), b.loops.len());
    assert_eq!(count(&b), count(&whole));
    assert!(b.measure_edge_deviation(seam) < 1e-15);
    assert!(!b.is_ring_face(face), "seamed");
}

/// A rim without a vertex on the seam is split there, on both its faces.
#[test]
fn a_rim_is_split_where_the_other_has_its_vertex() {
    let (mut b, face) = unseamed(BRep::cylinder(0.5, 2.0).unwrap());
    let rim = b.half_edges[b.loops[b.faces[face].outer_loop].half_edge].edge;
    let z = b.vertices[b.half_edges[b.edges[rim].half_edge].origin]
        .position
        .z;
    let at = Point3::new(-0.3, 0.4, z);
    b.split_edge_at_point(rim, at, &Tolerance::default())
        .unwrap();
    b.seam_ring_face(face, &Tolerance::default()).unwrap();
    b.validate().unwrap();
    assert_eq!(b.edges.len(), 4, "the seam found the vertex already there");
}

#[test]
fn a_face_with_a_seam_or_no_ring_is_left_as_it_was() {
    for body in [BRep::cylinder(0.5, 2.0), BRep::unit_cube()] {
        let mut b = body.unwrap();
        let before = b.content_digest();
        for face in b.faces.keys().collect::<Vec<_>>() {
            assert!(!b.is_ring_face(face));
            assert!(b.seam_ring_face(face, &Tolerance::default()).is_err());
        }
        assert_eq!(b.content_digest(), before);
    }
}
