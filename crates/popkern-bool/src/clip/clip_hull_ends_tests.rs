use super::extend_over_inside_ends;
use popkern_core::geometry::Point3;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::uv_projection::project_point_to_uv;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// The unit cube's top face (z = 1, x and y over [0, 1]).
fn top_face(cube: &BRep) -> FaceHandle {
    let top = cube.faces.keys().find(|&f| {
        let ps = cube.face_outer_loop_positions(f);
        !ps.is_empty() && ps.iter().all(|p| (p.z - 1.0).abs() < 1e-12)
    });
    top.unwrap_or_else(|| panic!("the unit cube has a top face"))
}

/// The top face's pcurve of the segment from `(x0, y0)` to `(x1, y1)`.
fn uv_line(
    cube: &BRep,
    face: FaceHandle,
    (x0, y0): (f64, f64),
    (x1, y1): (f64, f64),
) -> NurbsCurve {
    let surface = &cube.faces[face].surface.as_ref().expect("surface").geometry;
    let uv = |x: f64, y: f64| {
        let (u, v) = project_point_to_uv(surface, &Point3::new(x, y, 1.0)).expect("projects");
        Point3::new(u, v, 0.0)
    };
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![uv(x0, y0), uv(x1, y1)],
        weights: vec![1.0, 1.0],
    }
}

/// A record whose first crossing is a graze: the span before it lies
/// inside the face and joins the hull (scene 986).
#[test]
fn an_end_span_inside_the_face_joins_the_hull() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    let record = uv_line(&cube, face, (0.2, 0.5), (0.8, 0.5));
    assert_eq!(
        extend_over_inside_ends(&cube, face, &record, (0.5, 1.0)),
        (0.0, 1.0)
    );
}

/// The negative control: a record entering across the edge keeps its
/// hull, the span before the crossing outside.
#[test]
fn an_end_span_outside_the_face_keeps_the_hull() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    let record = uv_line(&cube, face, (-0.4, 0.5), (0.6, 0.5));
    assert_eq!(
        extend_over_inside_ends(&cube, face, &record, (0.4, 1.0)),
        (0.4, 1.0)
    );
}

/// A span riding the face's edge abstains throughout and keeps the hull.
#[test]
fn an_end_span_riding_the_edge_keeps_the_hull() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    let record = uv_line(&cube, face, (0.1, 0.0), (0.9, 0.0));
    assert_eq!(
        extend_over_inside_ends(&cube, face, &record, (0.5, 1.0)),
        (0.5, 1.0)
    );
}
