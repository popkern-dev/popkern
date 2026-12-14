//! An edgeless closed face gains its chart's seams, wound to its flag.

use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry, SurfaceOnFace};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle};

fn ball() -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center: Point3::new(1.0, -2.0, 0.5),
        radius: 1.5,
        axis: Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0),
    }
}

fn ring(major_radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Torus {
        center: Point3::new(1.0, -2.0, 0.5),
        axis: Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0),
        major_radius,
        minor_radius: 1.0,
    }
}

/// A body of one face with no edges, as an importer maps it.
fn edgeless(geometry: SurfaceGeometry, orientation: bool) -> (BRep, FaceHandle) {
    let mut b = BRep::new(Tolerance::default());
    let seed = b.mvfs(Point3::new(0.0, 0.0, 0.0)).unwrap();
    b.loops.remove(seed.loop_);
    b.vertices.remove(seed.vertex);
    b.faces[seed.face].outer_loop = Default::default();
    b.set_face_surface(
        seed.face,
        Some(SurfaceOnFace {
            geometry,
            orientation,
        }),
    );
    (b, seed.face)
}

/// The face's material is inside the surface when `outward`, else the
/// body holds all space but it, which `validate_all` refuses.
fn assert_valid_when(b: &BRep, outward: bool) {
    b.validate().unwrap();
    let found = b.validate_all();
    assert_eq!(found.is_empty(), outward, "{found:?}");
}

/// The loop's signed chart area, its fins checked to chain in the chart
/// up to a collapsed row and to lie on their edges' curves.
fn wound_area(b: &BRep, face: FaceHandle) -> f64 {
    let surface = &b.faces[face].surface.as_ref().unwrap().geometry;
    let mut area = 0.0;
    let start = b.loops[b.faces[face].outer_loop].half_edge;
    let mut h = start;
    loop {
        let pc = b.half_edges[h].pcurve.as_ref().unwrap();
        let curve = b.edges[b.half_edges[h].edge].curve.as_ref().unwrap();
        let along = b.fin_sense(h).unwrap();
        for k in 0..=8 {
            let f = f64::from(k) / 8.0;
            let q = pc.point_at(pc.t_start + (pc.t_end - pc.t_start) * f);
            let p = surface.point_at(q.x, q.y);
            let f = if along { f } else { 1.0 - f };
            let on = curve
                .geometry
                .point_at(curve.t_start + (curve.t_end - curve.t_start) * f);
            // The meridian's spline runs by a quarter at matched knots.
            if k % 4 == 0 {
                assert!(p.distance_to(&on) < 1e-12, "fin {h:?} at {f}: {p:?} {on:?}");
            }
        }
        let (a, z) = (pc.point_at(pc.t_start), pc.point_at(pc.t_end));
        area += 0.5 * (a.x * z.y - z.x * a.y);
        h = b.half_edges[h].next;
        if h == start {
            break;
        }
    }
    area
}

#[test]
fn a_whole_ball_gets_its_meridian_seam() {
    for flag in [false, true] {
        let (mut b, face) = edgeless(ball(), flag);
        assert_eq!(b.seam_whole_face(face).unwrap().len(), 1);
        assert_eq!((b.vertices.len(), b.edges.len(), b.faces.len()), (2, 1, 1));
        assert_valid_when(&b, !flag);
        // The primitive's own convention: its face is unflagged and
        // winds its chart the positive way.
        let sphere = BRep::sphere(1.5, Tolerance::default()).unwrap();
        let (f, d) = sphere.faces.iter().next().unwrap();
        let same = d.surface.as_ref().unwrap().orientation == flag;
        let expected = wound_area(&sphere, f) * if same { 1.0 } else { -1.0 };
        assert!((wound_area(&b, face) - expected).abs() < 1e-9);
        assert!(b.seam_whole_face(face).is_err(), "already seamed");
    }
}

#[test]
fn a_whole_ring_torus_gets_its_two_seams() {
    for flag in [false, true] {
        let (mut b, face) = edgeless(ring(3.0), flag);
        assert_eq!(b.seam_whole_face(face).unwrap().len(), 2);
        assert_eq!((b.vertices.len(), b.edges.len(), b.faces.len()), (1, 2, 1));
        assert_valid_when(&b, flag);
        let whole = std::f64::consts::TAU * std::f64::consts::TAU;
        let expected = if flag { whole } else { -whole };
        assert!((wound_area(&b, face) - expected).abs() < 1e-9);
    }
}

#[test]
fn a_face_it_cannot_seam_is_left_as_it_was() {
    // A spindle torus meets itself; a plane is not closed.
    for surface in [
        ring(0.5),
        SurfaceGeometry::Plane {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: Vec3::Z,
            u_axis: Vec3::new(1.0, 0.0, 0.0),
            v_axis: Vec3::new(0.0, 1.0, 0.0),
        },
    ] {
        let (mut b, face) = edgeless(surface, true);
        assert!(b.seam_whole_face(face).is_err());
        assert_eq!((b.vertices.len(), b.edges.len(), b.loops.len()), (0, 0, 0));
    }
}
