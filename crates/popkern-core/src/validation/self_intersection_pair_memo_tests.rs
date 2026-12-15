use super::face_key;
use crate::geometry::Point3;
use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle};

fn cube() -> (BRep, FaceHandle) {
    let b = BRep::unit_cube(Tolerance::default()).expect("cube");
    let top = b
        .faces
        .keys()
        .find(|&f| {
            b.face_outer_loop_positions(f)
                .iter()
                .all(|p| (p.z - 1.0).abs() < 1e-12)
        })
        .expect("top");
    (b, top)
}

/// A face's key reads everything a pair's verdict reads: a copy keys
/// alike, and moving a vertex, rewriting a pcurve, the surface, or an
/// edge's or vertex's tolerance each change it. Keying the surface
/// alone, the moved vertex kept the key (the failing state this guards).
#[test]
fn a_face_key_changes_with_anything_its_verdict_reads() {
    let (b, top) = cube();
    let key = face_key(&b, top).expect("key");
    assert_eq!(face_key(&b.clone(), top), Some(key), "a copy keys alike");

    let start = b.loops[b.faces[top].outer_loop].half_edge;
    let fin = b.half_edges[start].clone();

    let mut moved = b.clone();
    let p = moved.vertices[fin.origin].position;
    moved.set_vertex_position(fin.origin, Point3::new(p.x, p.y, p.z + 1e-9));
    assert_ne!(face_key(&moved, top), Some(key), "vertex position");

    let mut pcurve = b.clone();
    let shifted = fin.pcurve.as_ref().map(|pc| pc.translated_uv(1e-9, 0.0));
    pcurve.set_fin_pcurve(start, shifted);
    assert_ne!(face_key(&pcurve, top), Some(key), "pcurve");

    let mut surface = b.clone();
    surface.set_face_surface(
        top,
        Some(SurfaceOnFace {
            geometry: SurfaceGeometry::Plane {
                origin: Point3::new(0.0, 0.0, 1.0 + 1e-9),
                normal: Vec3::new(0.0, 0.0, 1.0),
                u_axis: Vec3::new(1.0, 0.0, 0.0),
                v_axis: Vec3::new(0.0, 1.0, 0.0),
            },
            orientation: true,
        }),
    );
    assert_ne!(face_key(&surface, top), Some(key), "surface");

    let mut edge_tol = b.clone();
    edge_tol.edges[fin.edge].tolerance = Some(1e-4);
    assert_ne!(face_key(&edge_tol, top), Some(key), "edge tolerance");

    let mut vertex_tol = b.clone();
    vertex_tol.vertices[fin.origin].tolerance = Some(1e-4);
    assert_ne!(face_key(&vertex_tol, top), Some(key), "vertex tolerance");

    // A face elsewhere is not read.
    let other = b.faces.keys().find(|&f| f != top).expect("other");
    let mut elsewhere = b.clone();
    let far = elsewhere.loops[elsewhere.faces[other].outer_loop].half_edge;
    let far_pcurve = elsewhere.half_edges[far]
        .pcurve
        .as_ref()
        .map(|pc| pc.translated_uv(1e-9, 0.0));
    if !elsewhere.faces[top]
        .outer_loop
        .eq(&elsewhere.half_edges[far].loop_)
    {
        elsewhere.set_fin_pcurve(far, far_pcurve);
        assert_eq!(face_key(&elsewhere, top), Some(key), "another face's fin");
    }
}
