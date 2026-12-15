//! Surface repair reads distances on their own sheet and keeps to the
//! faces the blend authored (PK-1415).

use super::{correct_face_surfaces, max_fit_score};
use popkern_core::geometry::nurbs_surface::NurbsSurface;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry, SurfaceOnFace};
use popkern_core::geometry::{Point3, PortableMath, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// A thread flank: a degree-3 helical ribbon running from radius 1.0 to
/// 1.3 and rising 0.12 across, 12 turns at a 0.35 pitch, its control
/// net on 30 stations a turn (a coiled multi-sheet chart).
fn flank() -> NurbsSurface {
    let (turns, per_turn, pitch) = (12.0, 30usize, 0.35);
    let n = (turns as usize) * per_turn + 1;
    let p = 3;
    let mut knots_v = vec![0.0; p + 1];
    let interior = n - p - 1;
    for i in 1..=interior {
        knots_v.push(i as f64 / (interior + 1) as f64);
    }
    knots_v.extend(vec![1.0; p + 1]);
    let mut control_points = Vec::new();
    for (r, rise) in [(1.0, 0.0), (1.3, 0.12)] {
        for i in 0..n {
            let t = i as f64 / (n - 1) as f64;
            let a = std::f64::consts::TAU * turns * t;
            control_points.push(Point3::new(
                r * a.pcos(),
                r * a.psin(),
                pitch * turns * t + rise,
            ));
        }
    }
    NurbsSurface {
        degree_u: 1,
        degree_v: p,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v,
        control_points,
        num_u: 2,
        num_v: n,
        weights: vec![1.0; 2 * n],
    }
}

/// Points on a coiled flank read as on it: the fit score is the
/// distance to the nearest point of the surface, wherever on the coil
/// the point lies. Read with the construction projector, the score of
/// these points was a turn's distance at some stations (the failing
/// state, recorded when the score used `project_point_to_uv`).
#[test]
fn points_on_a_coiled_flank_fit_it() {
    let surface = flank();
    let geometry = SurfaceGeometry::Nurbs(surface.clone());
    let points: Vec<Point3> = (0..400)
        .map(|k| {
            let u = [0.0, 0.03, 0.5, 0.97, 1.0][k % 5];
            let v = (k as f64 + 0.37) / 400.0;
            surface.point_at(u, v)
        })
        .collect();
    let score = max_fit_score(&geometry, &points);
    assert!(score < 1e-7, "points on the flank read {score:.3e} off it");
}

/// The top face of a unit cube, its surface replaced by a plane `lift`
/// above it.
fn cube_with_lifted_top(lift: f64) -> (BRep, FaceHandle) {
    let mut cube = BRep::unit_cube(Tolerance::default()).expect("cube");
    let top = cube
        .faces
        .keys()
        .find(|&f| {
            cube.face_outer_loop_positions(f)
                .iter()
                .all(|p| (p.z - 1.0).abs() < 1e-12)
        })
        .expect("top face");
    let surface = SurfaceOnFace {
        geometry: SurfaceGeometry::Plane {
            origin: Point3::new(0.0, 0.0, 1.0 + lift),
            normal: Vec3::new(0.0, 0.0, 1.0),
            u_axis: Vec3::new(1.0, 0.0, 0.0),
            v_axis: Vec3::new(0.0, 1.0, 0.0),
        },
        orientation: true,
    };
    cube.set_face_surface(top, Some(surface));
    (cube, top)
}

/// The plane z = 1: a surface that fits the top face's vertices.
fn top_plane() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 1.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// A face the blend did not author keeps its surface even when it does
/// not fit its vertices and a candidate does; a face it changed is
/// repaired as before (the contrast). Without the scope the untouched
/// face is repaired too (the failing state, recorded by removing it).
#[test]
fn repair_keeps_to_the_faces_the_blend_authored() {
    let (source, top) = cube_with_lifted_top(0.5);
    let mut served = source.clone();
    correct_face_surfaces(&mut served, &source, &[top_plane()]);
    assert_eq!(
        served.faces[top].surface, source.faces[top].surface,
        "an untouched face keeps its surface"
    );

    let (lifted, top) = cube_with_lifted_top(0.5);
    let (original, _) = cube_with_lifted_top(0.0);
    let mut served = lifted.clone();
    correct_face_surfaces(&mut served, &original, &[top_plane()]);
    assert_eq!(
        served.faces[top].surface.as_ref().map(|s| &s.geometry),
        Some(&top_plane()),
        "a face whose surface the blend wrote is repaired"
    );
}
