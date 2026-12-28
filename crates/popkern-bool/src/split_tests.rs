use popkern_core::geometry::curve::{CurveEval as _, CurveGeometry};
use popkern_core::geometry::curve_account::CurveAccount;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, FaceHandle};

use super::{Cut, Split};

/// A curve as the splitter reads it: by its points alone.
fn on(curve: CurveGeometry, to: f64) -> CurveOnSurface {
    let curve = curve.to_nurbs_in_range((0.0, to));
    let (t0, t1) = curve.parameter_range();
    let is_closed = curve.point_at(t0).distance_to(&curve.point_at(t1)) < 1e-12;
    CurveOnSurface {
        curve_uv1: curve.clone(),
        curve_uv2: curve.clone(),
        curve_3d: curve,
        is_closed,
        account: CurveAccount::given(is_closed),
    }
}

fn line(p: [f64; 3], q: [f64; 3]) -> CurveOnSurface {
    let [p, q] = [p, q].map(|[x, y, z]| Point3::new(x, y, z));
    let along = CurveGeometry::Line {
        origin: p,
        direction: q - p,
    };
    on(along, 1.0)
}

fn circle(centre: [f64; 3], radius: f64) -> CurveOnSurface {
    let [x, y, z] = centre;
    let round = CurveGeometry::Circle {
        center: Point3::new(x, y, z),
        normal: Vec3::new(0.0, 0.0, 1.0),
        radius,
    };
    on(round, std::f64::consts::TAU)
}

/// The face holding `p` inside.
fn face_at(body: &BRep, p: [f64; 3]) -> FaceHandle {
    let p = Point3::new(p[0], p[1], p[2]);
    (body.faces.keys())
        .find(|&f| {
            body.face_point_trim_containment(f, &p)
                .is_some_and(|c| c.distance < 1e-9)
        })
        .expect("a face there")
}

fn cube_top() -> (BRep, FaceHandle) {
    let cube = BRep::unit_cube().expect("cube");
    let top = face_at(&cube, [0.4, 0.3, 1.0]);
    (cube, top)
}

fn split(body: BRep, face: FaceHandle, curves: &[CurveOnSurface]) -> Split {
    let cuts: Vec<Cut<'_>> = curves
        .iter()
        .map(|curve| Cut {
            faces: vec![face],
            curve,
        })
        .collect();
    let split = Split::along(body, &cuts).expect("split");
    let errors = split.body.validate_all();
    assert!(errors.is_empty(), "{errors:?}");
    split
}

/// The pieces `face` is in.
fn pieces(split: &Split, face: FaceHandle) -> usize {
    (split.body.faces.keys())
        .filter(|&f| split.origin(f) == face)
        .count()
}

/// Two curves crossing inside the face make four pieces, whichever comes
/// first: neither is cut only at its ends.
#[test]
fn curves_that_cross_part_the_face_in_four() {
    let (cube, top) = cube_top();
    let mut curves = vec![
        line([0.3, 0.0, 1.0], [0.4, 1.0, 1.0]),
        line([0.0, 0.6, 1.0], [1.0, 0.7, 1.0]),
    ];
    for _ in 0..2 {
        assert_eq!(pieces(&split(cube.clone(), top, &curves), top), 4);
        curves.reverse();
    }
}

/// Two that end on each other, a corner inside the face, part it once.
#[test]
fn curves_that_end_on_each_other_part_the_face_together() {
    let (cube, top) = cube_top();
    let curves = [
        line([0.5, 0.0, 1.0], [0.5, 0.5, 1.0]),
        line([0.0, 0.5, 1.0], [0.5, 0.5, 1.0]),
    ];
    assert_eq!(pieces(&split(cube, top, &curves), top), 2);
}

/// A curve that ends inside the face parts nothing and is not left there.
#[test]
fn a_curve_that_ends_inside_leaves_no_trace_on_the_face() {
    let (cube, top) = cube_top();
    let split = split(cube, top, &[line([0.5, 0.0, 1.0], [0.5, 0.5, 1.0])]);
    assert_eq!(pieces(&split, top), 1);
    assert_eq!(split.body.edges.len(), 13); // The edge it ends on is in two.
    assert!(split.body.face_vertex_loops(top).is_empty());
}

#[test]
fn a_ring_inside_the_face_is_a_hole_and_the_disc_in_it() {
    let (cube, top) = cube_top();
    let split = split(cube, top, &[circle([0.5, 0.5, 1.0], 0.2)]);
    assert_eq!(pieces(&split, top), 2);
    assert_eq!(split.body.faces[top].inner_loops.len(), 1);
}

/// A ring round a cylinder is cut where it runs over the seam, wherever its
/// own closure lies, and both of its ends stand on that one vertex.
#[test]
fn a_ring_round_a_cylinder_is_cut_at_the_seam() {
    let rod = BRep::cylinder(0.3, 2.0).expect("rod");
    let side = face_at(&rod, [-0.3, 0.0, 1.0]);
    let split = split(rod, side, &[circle([0.0, 0.0, 0.7], 0.3)]);
    assert_eq!(pieces(&split, side), 2);
}
