use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, LoopHandle, VertexHandle};

/// The cylinder's lateral face, its loop and the bottom seam vertex the
/// loop leaves twice.
fn lateral_twice(c: &BRep) -> (FaceHandle, LoopHandle, VertexHandle) {
    c.faces
        .iter()
        .find_map(|(f, face)| {
            let l = face.outer_loop;
            let fins = c.loop_fins(l);
            fins.iter()
                .map(|&h| c.half_edges[h].origin)
                .find(|&v| {
                    fins.iter()
                        .filter(|&&h| c.half_edges[h].origin == v)
                        .count()
                        == 2
                })
                .map(|v| (f, l, v))
        })
        .expect("a loop through a vertex twice")
}

/// Right corners are read as such and left alone.
#[test]
fn a_face_met_twice_with_its_corners_right_is_untouched() {
    let mut c = BRep::cylinder(1.0, 2.0, Tolerance::default()).expect("cylinder");
    let (face, _, v) = lateral_twice(&c);
    assert!(c.vertex_neighbourhood(v).is_manifold());
    assert_eq!(c.wedges_hold_no_fin(face, v), Some(true));
    assert_eq!(c.repair_pinch_corners_on(face), 0);
}

/// Parting the lateral loop at the seam vertex crosses its corners: each
/// sweeps the cap's sector and the vertex reads as two fans (the
/// negative control). The repair swaps them back by joining the loops,
/// and the vertex is a manifold again.
#[test]
fn crossed_corners_are_swapped_back() {
    let mut c = BRep::cylinder(1.0, 2.0, Tolerance::default()).expect("cylinder");
    let (face, l, v) = lateral_twice(&c);
    c.split_loop_at_vertex(face, l, v).expect("parts");
    assert!(
        !c.vertex_neighbourhood(v).is_manifold(),
        "crossed: two fans"
    );
    assert_eq!(c.wedges_hold_no_fin(face, v), Some(false));
    assert_eq!(c.repair_pinch_corners_on(face), 1);
    assert!(c.vertex_neighbourhood(v).is_manifold());
    assert!(c.faces[face].inner_loops.is_empty());
    assert!(c.validate().is_ok());
}
