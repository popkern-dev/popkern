use crate::error::ValidationError;
use crate::geometry::Point3;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, VertexHandle};

/// A bow-tie prism with each cap's corner at (1, 1) made one vertex and
/// the caps parted at it (`split_faces_at_pinches`): each cap is two
/// triangles on one plane meeting at the vertex.
fn parted_bow_tie_prism() -> BRep {
    let ring = |z: f64| {
        vec![
            Point3::new(0.0, 0.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(2.0, 0.0, z),
            Point3::new(2.0, 2.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(0.0, 2.0, z),
        ]
    };
    let mut b =
        BRep::polygon_frustum(&ring(0.0), &ring(1.0), Tolerance::default()).expect("bow-tie prism");
    for z in [0.0, 1.0] {
        let at = Point3::new(1.0, 1.0, z);
        let pair: Vec<VertexHandle> = b
            .vertices
            .iter()
            .filter(|(_, v)| v.position.distance_to(&at) < 1e-12)
            .map(|(h, _)| h)
            .collect();
        let [keep, gone] = pair[..] else {
            panic!("two corners at {at:?}: {pair:?}");
        };
        b.glue_vertices(keep, gone).expect("glues");
    }
    assert_eq!(b.split_faces_at_pinches(), 2);
    b
}

/// The two pieces of the top cap: faces on one geometry whose outer
/// loops lie at z = 1.
fn top_pieces(b: &BRep) -> (FaceHandle, FaceHandle) {
    let top: Vec<FaceHandle> = b
        .faces
        .keys()
        .filter(|&f| {
            b.face_outer_loop_positions(f)
                .iter()
                .all(|p| (p.z - 1.0).abs() < 1e-12)
        })
        .collect();
    let [a, c] = top[..] else {
        panic!("two top pieces: {top:?}");
    };
    (a, c)
}

/// The pieces' uv boxes overlap (both reach the vertex), so the box
/// exemption cannot clear them; their trims are apart in the chart. On
/// a plane the solver also clears them; the failing state is free-form
/// (a NURBS ball face's pieces read coincident everywhere, pinned on
/// tier scene 11037 in `generated_corpus_found/pinch_faces.rs`).
#[test]
fn pieces_of_a_parted_face_are_not_a_self_intersection() {
    let b = parted_bow_tie_prism();
    let (a, c) = top_pieces(&b);
    let surface = b.faces[a].surface.as_ref().expect("plane").geometry.clone();
    assert!(b.same_chart_outer_domains_apart(a, c, &surface));
    if let Err(ValidationError::SelfIntersection { face_a, face_b, .. }) =
        b.validate_self_intersection_among(&[a, c])
    {
        panic!("pieces {face_a:?} and {face_b:?} reported intersecting");
    }
}

/// The overlap control: a face against itself (its trim over its own)
/// is not apart, so a genuinely folded pair still gets the full check.
#[test]
fn a_face_over_itself_is_not_apart() {
    let b = parted_bow_tie_prism();
    let (a, _) = top_pieces(&b);
    let surface = b.faces[a].surface.as_ref().expect("plane").geometry.clone();
    assert!(!b.same_chart_outer_domains_apart(a, a, &surface));
}
