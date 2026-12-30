use super::*;
use crate::geometry::transform::Transform3;
use crate::topology::BRep;

const GAP: f64 = 5e-6;

fn face_facing(b: &BRep, way: Vec3) -> FaceHandle {
    b.faces
        .iter()
        .find(|(_, f)| {
            f.surface.as_ref().is_some_and(|s| {
                let (u, v) = s
                    .geometry
                    .closest_point(&Point3::new(0.0, 0.0, 0.0))
                    .unwrap();
                let sense = if s.orientation { 1.0 } else { -1.0 };
                let n = s.geometry.normal_at(u, v).normalized().unwrap() * sense;
                n.dot(&way).abs() > 0.999 && n.dot(&way) > 0.0
            })
        })
        .map(|(h, _)| h)
        .unwrap()
}

fn lowered(b: &BRep, f: FaceHandle, by: Vec3) -> SurfaceOnFace {
    let mut s = b.faces[f].surface.clone().unwrap();
    if let SurfaceGeometry::Plane { origin, .. } = &mut s.geometry {
        *origin = *origin + by;
    }
    s
}

#[test]
fn a_boxs_floor_goes_down_and_its_walls_with_it() {
    let mut b = BRep::unit_cube().unwrap();
    let floor = face_facing(&b, Vec3::new(0.0, 0.0, -1.0));
    let onto = lowered(&b, floor, Vec3::new(0.0, 0.0, -GAP));
    let brought = b.bring_faces_onto(&[(floor, onto)]).unwrap();
    assert_eq!(brought.edges.len(), 4);
    assert!((brought.farthest - GAP).abs() < 1e-15);
    assert!(b.validate_all().is_empty(), "{:?}", b.validate_all());
    // Every wall was lengthened: nothing is left open.
    assert!(b.tolerant_entities().is_empty());
    let low = b
        .vertices
        .values()
        .filter(|v| (v.position.z + GAP).abs() < 1e-15);
    assert_eq!(low.count(), 4);
}

/// A leaning floor meets two of the walls in lines that lean with it.
#[test]
fn a_leaning_surface_takes_the_walls_to_where_it_meets_them() {
    let mut b = BRep::unit_cube().unwrap();
    let floor = face_facing(&b, Vec3::new(0.0, 0.0, -1.0));
    let mut onto = lowered(&b, floor, Vec3::new(0.0, 0.0, 0.0));
    if let SurfaceGeometry::Plane { normal, u_axis, .. } = &mut onto.geometry {
        let lean = Transform3::rotation_y(GAP);
        *normal = lean.apply_direction(normal);
        *u_axis = lean.apply_direction(u_axis);
    }
    b.bring_faces_onto(&[(floor, onto)]).unwrap();
    assert!(b.validate_all().is_empty(), "{:?}", b.validate_all());
    assert!(b.tolerant_entities().is_empty());
}

/// A rod's round end keeps its circle, moved along the rod.
#[test]
fn a_rods_end_keeps_its_circle() {
    let mut b = BRep::cylinder(0.01, 0.05).unwrap();
    let end = face_facing(&b, Vec3::new(0.0, 0.0, -1.0));
    let onto = lowered(&b, end, Vec3::new(0.0, 0.0, -GAP));
    let brought = b.bring_faces_onto(&[(end, onto)]).unwrap();
    assert!(b.validate_all().is_empty(), "{:?}", b.validate_all());
    assert!(b.tolerant_entities().is_empty());
    for e in brought.edges {
        let kept = &b.edges[e].curve.as_ref().unwrap().geometry;
        let circle = matches!(kept, CurveGeometry::Nurbs(c) if c.control_points.len() == 9);
        assert!(circle, "{kept:?}");
    }
}

/// An arc that grows round its axis runs on to a corner that slid along a
/// straight side beside it; a free-form one is left to be fitted anew.
/// Recorded failing state: the arc stopped 1.8e-6 short of its corner, and
/// nothing said so.
#[test]
fn a_grown_arc_runs_on_to_its_corner() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let arc = CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center: origin,
            normal: Vec3::Z,
            radius: 1.0,
        },
        t_start: 0.3,
        t_end: 1.2,
    };
    let ends = [0.3 - GAP, 1.2 + GAP].map(|t| arc.geometry.point_at(t));
    let mut grown = arc.clone();
    assert!(run_to(&mut grown, ends));
    let at = |t: f64| grown.geometry.point_at(t);
    assert!(at(grown.t_start).distance_to(&ends[0]) <= 1e-8);
    assert!(at(grown.t_end).distance_to(&ends[1]) <= 1e-8);

    let params: Vec<f64> = (0..=8).map(|i| i as f64 / 8.0).collect();
    let points: Vec<Point3> = params
        .iter()
        .map(|s| arc.geometry.point_at(0.3 + 0.9 * s))
        .collect();
    let mut fitted = CurveOnEdge {
        geometry: CurveGeometry::Nurbs(interpolate_curve(&points, &params, 3).unwrap()),
        t_start: 0.0,
        t_end: 1.0,
    };
    assert!(!run_to(&mut fitted, ends));
    assert_eq!((fitted.t_start, fitted.t_end), (0.0, 1.0));
}
