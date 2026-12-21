use super::*;
use popkern_core::geometry::Vec3;
use popkern_core::resolution::LINEAR as L;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::VertexHandle;

/// A unit cube with one corner moved `d` off its edges' ends, and the
/// corner's handle and new place.
fn cube_with_corner_off(d: f64) -> (BRep, VertexHandle, Point3) {
    let tol = Tolerance::default();
    let mut cube = BRep::prism(
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        tol,
    )
    .expect("cube");
    let v = cube.vertices.keys().next().expect("vertex");
    let p = cube.vertices[v].position + Vec3::new(d, 0.0, 0.0);
    cube.vertices[v].position = p;
    (cube, v, p)
}

/// A corner 1.5 tolerances off its edges' ends, at an anchor whose
/// group grew to three, takes that distance as its
/// tolerance (contract item 1; its edges keep theirs), and the body
/// validates (it reads open before). Past the group's tolerance, or at
/// no anchor, nothing changes.
#[test]
fn a_vertex_at_an_anchor_records_its_edges_ends() {
    let (mut cube, v, p) = cube_with_corner_off(1.5 * L);
    assert!(cube.validate().is_err());
    record_vertex_reaches(&mut cube, &[(p, 3.0 * L)]);
    let t = cube.vertex_tolerance(v);
    assert!((1.49 * L..1.6 * L).contains(&t), "vertex tolerance {t}");
    assert!(cube.edges.values().all(|e| e.tolerance.is_none()));
    assert!(cube.tolerance_census().holds_contract());
    assert!(cube.validate().is_ok(), "{:?}", cube.validate());
    for reaches in [
        vec![(p, 1.2 * L)],
        vec![(Point3::new(9.0, 9.0, 9.0), 3.0 * L)],
    ] {
        let (mut cube, v, _) = cube_with_corner_off(1.5 * L);
        record_vertex_reaches(&mut cube, &reaches);
        assert!(cube.vertex_tolerance(v) <= L);
    }
}
