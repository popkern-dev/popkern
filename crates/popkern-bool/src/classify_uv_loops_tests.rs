use popkern_core::geometry::Point3;
use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::topology::BRep;

use super::{
    LoopSide, hit_inside_inner_loop, hit_inside_outer_loop, loop_side_exact, point_in_loop_exact,
    uv_point_in_loop,
};

/// A box [-10, 10]² × [-5, 0] united with a ball of radius 3 at the
/// origin: its top face holds the ball's equator as a hole.
fn holed_top() -> (BRep, popkern_core::topology::FaceHandle) {
    let rect = |z: f64| {
        vec![
            Point3::new(-10.0, -10.0, z),
            Point3::new(10.0, -10.0, z),
            Point3::new(10.0, 10.0, z),
            Point3::new(-10.0, 10.0, z),
        ]
    };
    let bx = BRep::polygon_frustum(&rect(-5.0), &rect(0.0)).expect("box");
    let ball = BRep::sphere(3.0).expect("ball");
    let body = crate::boolean(crate::BoolOperation::Union, bx, ball, None).expect("union");
    let face = body
        .faces
        .iter()
        .find(|(_, f)| !f.inner_loops.is_empty())
        .map(|(h, _)| h)
        .expect("holed face");
    (body, face)
}

#[test]
fn a_hole_rim_tells_inside_beyond_the_tolerance_from_on_the_rim() {
    let (body, face) = holed_top();
    let f = &body.faces[face];
    let hole = f.inner_loops[0];
    let surface = &f.surface.as_ref().expect("surface").geometry;
    let side_at = |r: f64| {
        let angle: f64 = 1.0;
        let p = Point3::new(r * angle.cos(), r * angle.sin(), 0.0);
        let (u, v) = surface.closest_point(&p).expect("uv");
        (
            loop_side_exact(&body, hole, u, v),
            point_in_loop_exact(&body, hole, u, v),
        )
    };
    // Two tolerances inside the rim: in the hole, though the rim's
    // polygon chords (sagitta 3.6e-3 at 64 stations) pass outside it.
    let l = popkern_core::resolution::LINEAR;
    assert_eq!(side_at(3.0 - 2.0 * l), (Some(LoopSide::Inside), Some(true)));
    assert_eq!(side_at(3.0 - 0.5 * l), (Some(LoopSide::OnRim), Some(true)));
    assert_eq!(side_at(3.0 + 0.5 * l), (Some(LoopSide::OnRim), Some(true)));
    assert_eq!(
        side_at(3.0 + 2.0 * l),
        (Some(LoopSide::Outside), Some(false))
    );
    assert_eq!(side_at(1.0), (Some(LoopSide::Inside), Some(true)));
    assert_eq!(side_at(5.0), (Some(LoopSide::Outside), Some(false)));
}

#[test]
fn a_straight_hole_rim_is_on_the_rim_within_the_tolerance() {
    // A block [0, 2]³ less a unit cube from its top: the top face holds
    // the square [0.5, 1.5]² as a hole. A point on a side of the square
    // is on the rim whichever way the crossing count rounds it (the
    // hole filter dropped the refilled pocket's rim pieces as inside).
    let cube = |at: f64, s: f64, z: f64| {
        let rect = |h: f64| {
            vec![
                Point3::new(at, at, h),
                Point3::new(at + s, at, h),
                Point3::new(at + s, at + s, h),
                Point3::new(at, at + s, h),
            ]
        };
        BRep::polygon_frustum(&rect(z), &rect(z + s)).expect("cube")
    };
    let body = crate::boolean(
        crate::BoolOperation::Subtraction,
        cube(0.0, 2.0, 0.0),
        cube(0.5, 1.0, 1.0),
        None,
    )
    .expect("pocket");
    let (_, f) = body
        .faces
        .iter()
        .find(|(_, f)| !f.inner_loops.is_empty())
        .expect("holed face");
    let hole = f.inner_loops[0];
    let surface = &f.surface.as_ref().expect("surface").geometry;
    let side_at = |x: f64, y: f64| {
        let (u, v) = surface.closest_point(&Point3::new(x, y, 2.0)).expect("uv");
        loop_side_exact(&body, hole, u, v)
    };
    for (x, y) in [(0.5, 1.0), (1.0, 0.5), (1.5, 1.2), (0.7, 1.5), (0.5, 0.5)] {
        assert_eq!(side_at(x, y), Some(LoopSide::OnRim), "({x}, {y})");
    }
    let l = popkern_core::resolution::LINEAR;
    assert_eq!(side_at(0.5 + 0.5 * l, 1.0), Some(LoopSide::OnRim));
    assert_eq!(side_at(0.5 + 2.0 * l, 1.0), Some(LoopSide::Inside));
    assert_eq!(side_at(0.5 - 2.0 * l, 1.0), Some(LoopSide::Outside));
    assert_eq!(side_at(1.0, 1.0), Some(LoopSide::Inside));
}

/// A ring missing a pcurve says nothing: the outer loop read "inside"
/// wherever the ray hit, a hole "outside", or what its other edges bound.
#[test]
fn a_ring_missing_a_pcurve_does_not_say() {
    let mut cube = BRep::unit_cube().expect("cube");
    let face = cube.faces.keys().next().expect("face");
    let outer = cube.faces[face].outer_loop;
    let far = (50.0, 50.0);
    assert_eq!(
        hit_inside_outer_loop(&cube, face, far.0, far.1),
        Some(false)
    );
    assert_eq!(uv_point_in_loop(&cube, outer, far.0, far.1), Some(false));
    let fin = cube.loops[outer].half_edge;
    cube.set_fin_pcurve(fin, None);
    assert_eq!(hit_inside_outer_loop(&cube, face, far.0, far.1), None);
    assert_eq!(uv_point_in_loop(&cube, outer, far.0, far.1), None);

    let (mut body, holed) = holed_top();
    assert_eq!(hit_inside_inner_loop(&body, holed, 50.0, 50.0), Some(false));
    let hole = body.faces[holed].inner_loops[0];
    let fin = body.loops[hole].half_edge;
    body.set_fin_pcurve(fin, None);
    assert_eq!(hit_inside_inner_loop(&body, holed, 50.0, 50.0), None);
}
