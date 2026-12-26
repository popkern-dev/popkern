use super::*;
use popkern_core::geometry::{Point3, Vec3};

/// A ball with a side cut off keeps its seam as its outer loop, whichever
/// loop a merge left there, and the slit sweep leaves both. Recorded failing
/// state: the seam was swept away and the ring bounded the cap (corpus SG-X3
/// 4089).
#[test]
fn a_seam_left_as_a_hole_is_the_outline_again() {
    let ball = BRep::sphere(1.0).expect("ball");
    // A cutter whose side meets the ball off its seam and its poles: x < -0.5.
    let p = |x: f64, y: f64| Point3::new(x, y, -2.0);
    let profile = [p(-3.0, -2.0), p(-0.5, -2.0), p(-0.5, 2.0), p(-3.0, 2.0)];
    let block = BRep::prism(&profile, Vec3::Z, 4.0).expect("block");
    let mut cut = crate::boolean(crate::BoolOperation::Subtraction, ball, block).expect("cut");
    let (face, data) = cut
        .faces
        .iter()
        .find(|(f, d)| !d.inner_loops.is_empty() && bounds_whole_chart(&cut, *f, d.outer_loop))
        .map(|(f, d)| (f, d.clone()))
        .expect("the ball's face on its seam, the cut a hole");
    let (seam, ring) = (data.outer_loop, data.inner_loops[0]);
    cut.set_face_inner_loops(face, vec![seam]);
    cut.set_face_outer_loop(face, ring);
    let swept = super::super::slit_retire::retire_pure_slit_faces(&mut cut);
    assert_eq!(swept, 0, "the seam is no slit");
    outline_as_outer(&mut cut, face);
    assert_eq!(cut.faces[face].outer_loop, seam);
    assert_eq!(cut.faces[face].inner_loops, vec![ring]);
}

/// A ball in three pieces, two of them meeting along a chain, comes whole
/// again with its hollow: (A ∪ B) − C with C's ball cut by both. The chain's
/// merge keeps the seam's copies a period apart. Recorded failing state: C's
/// cap closed the hollow and the result was A ∪ B ∪ C (corpus SG-X3 4089).
#[test]
fn a_ball_taken_from_two_bodies_keeps_its_hollow() {
    use crate::partition::{SetExpr, nary_boolean};
    let block = |x0: f64, x1: f64, y0: f64, y1: f64, z: f64| {
        let p = |x: f64, y: f64| Point3::new(x, y, -z);
        let profile = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
        BRep::prism(&profile, Vec3::Z, 2.0 * z).expect("block")
    };
    // A reaches past the ball but for a cap at +y; B crosses that cap's rim.
    let (a, b) = (
        block(-3.0, 3.0, -3.0, 0.5, 3.0),
        block(0.2, 3.0, 0.2, 3.0, 0.3),
    );
    let ball = BRep::sphere(1.0).expect("ball");
    let expr = SetExpr::body(0)
        .or(SetExpr::body(1))
        .minus(SetExpr::body(2));
    let cut = nary_boolean(&[&a, &b, &ball], &expr, &Default::default()).expect("cut");
    let walls: Vec<_> = cut
        .faces
        .iter()
        .filter(|(_, d)| {
            use popkern_core::geometry::surface::SurfaceGeometry;
            d.surface
                .as_ref()
                .is_some_and(|s| matches!(s.geometry, SurfaceGeometry::Sphere { .. }))
        })
        .collect();
    let [(face, data)] = walls[..] else {
        panic!("one hollow, {} faces", walls.len());
    };
    assert!(bounds_whole_chart(&cut, face, data.outer_loop));
    assert_eq!(data.inner_loops.len(), 1, "open where both bodies end");
}
