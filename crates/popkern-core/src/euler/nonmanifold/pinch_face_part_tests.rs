use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::uv_projection::project_point_to_uv;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, LoopHandle, VertexHandle};

/// A cube's top face split along its diagonal, then carried as one face
/// holding both triangles' boundaries (the second an inner loop sharing
/// the diagonal's two vertices with the outer): the form scene 222's
/// face came out in. Returns the face, the inner loop and a diagonal
/// vertex.
fn two_discs_on_one_face() -> (BRep, FaceHandle, LoopHandle, VertexHandle) {
    let mut c = BRep::unit_cube().expect("cube");
    let top = c
        .faces
        .keys()
        .find(|&f| {
            let p = c.face_outer_loop_positions(f);
            !p.is_empty() && p.iter().all(|q| (q.z - 1.0).abs() < 1e-9)
        })
        .expect("top face");
    let corners = c.face_outer_loop_positions(top);
    let (a, b) = (corners[0], corners[2]);
    let surface = c.faces[top].surface.clone().expect("surface");
    let uv = |p| {
        let (u, v) = project_point_to_uv(&surface.geometry, &p).expect("uv");
        crate::geometry::Point3::new(u, v, 0.0)
    };
    let line = |p, q| NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![p, q],
        weights: vec![1.0, 1.0],
    };
    let split = c
        .split_face(top, &line(uv(a), uv(b)), &line(a, b), &Tolerance::default())
        .expect("split");
    let (keep, gone) = (split.face_a, split.face_b);
    let inner = c.faces[gone].outer_loop;
    c.faces.remove(gone);
    c.loops[inner].face = keep;
    c.faces[keep].inner_loops.push(inner);
    let v = c
        .loop_fins(inner)
        .into_iter()
        .map(|h| c.half_edges[h].origin)
        .find(|&v| (c.vertices[v].position - a).length() < 1e-9)
        .expect("diagonal vertex");
    (c, keep, inner, v)
}

/// The inner loop is parted out as its own face: the body holds two
/// triangles again, valid, with as many faces as after the split. As
/// one face it was a disc with a hole touching its rim twice (the
/// negative control: one face fewer, the face read twice at the
/// diagonal's vertex).
#[test]
fn a_loop_sharing_two_vertices_with_the_rim_becomes_a_face() {
    let (mut c, face, inner, v) = two_discs_on_one_face();
    let faces = c.faces.len();
    assert_eq!(c.faces[face].inner_loops, vec![inner], "control: one face");
    let given = c.clone();
    c.begin_history();
    let new = c.part_face_at_loop(face, inner).expect("parts");
    assert_eq!(
        c.origin(new.into()),
        crate::topology::entity_history::Origin::Piece(vec![given.source(face)])
    );
    assert_eq!(c.faces.len(), faces + 1);
    assert_eq!(c.faces[new].outer_loop, inner);
    assert!(c.faces[face].inner_loops.is_empty());
    assert!(c.faces[new].surface.is_some());
    assert!(c.vertex_neighbourhood(v).is_manifold());
    assert!(c.validate().is_ok(), "{:?}", c.validate());
}

/// The outer loop is no inner loop, and nothing changes.
#[test]
fn the_outer_loop_is_declined() {
    let (mut c, face, _, _) = two_discs_on_one_face();
    let outer = c.faces[face].outer_loop;
    let faces = c.faces.len();
    assert!(c.part_face_at_loop(face, outer).is_err());
    assert_eq!(c.faces.len(), faces);
}
