//! Every face a blend serves says where it came from (PK-1426): a
//! fillet's or bevel's of the edge it rounds, a corner's of the vertex it
//! covers, and a face the blend only trimmed is still that face.

use std::collections::HashSet;

use popkern_blend::unfillet::unfillet_face;
use popkern_blend::{
    BlendResult, ChamferKind, ChamferOptions, ChamferSpec, FilletOptions, FilletRadius, FilletSpec,
    chamfer_edges, fillet_edges,
};
use popkern_core::geometry::CurveEval;
use popkern_core::precision::EntityHandle;
use popkern_core::topology::entity_history::Origin;
use popkern_core::topology::{BRep, EdgeHandle, VertexHandle};

fn fillet(body: &BRep, edges: &[EdgeHandle], radius: f64) -> BlendResult {
    let specs: Vec<FilletSpec> = edges
        .iter()
        .map(|&edge| FilletSpec {
            edge,
            radius: FilletRadius::Constant(radius),
        })
        .collect();
    fillet_edges(body, &specs, &FilletOptions::default()).expect("fillets")
}

fn chamfer(body: &BRep, edges: &[EdgeHandle], distance: f64) -> BlendResult {
    let specs: Vec<ChamferSpec> = edges
        .iter()
        .map(|&edge| ChamferSpec {
            edge,
            kind: ChamferKind::Equal(distance),
        })
        .collect();
    chamfer_edges(body, &specs, &ChamferOptions::default()).expect("chamfers")
}

/// A corner of `body` and the edges that meet there.
fn corner(body: &BRep) -> (VertexHandle, Vec<EdgeHandle>) {
    let vertex = body.vertices.keys().next().expect("a corner");
    let ends = |e: &EdgeHandle| body.edge_vertices(*e).expect("ends");
    let edges = body.edges.keys();
    let meet = edges.filter(|e| ends(e).0 == vertex || ends(e).1 == vertex);
    (vertex, meet.collect())
}

/// Every edge and vertex said to be a piece of one of `input`'s is still
/// where that one is: a rail built on the old edge's handle is no piece of
/// it.
fn assert_boundaries(what: &str, input: &BRep, result: &BRep) {
    let sources = |entity: EntityHandle| match result.origin(entity) {
        Origin::Piece(of) => of.into_iter().map(|s| s.entity).collect(),
        _ => Vec::new(),
    };
    for (vertex, data) in result.vertices.iter() {
        for source in sources(vertex.into()) {
            let EntityHandle::Vertex(v) = source else {
                panic!("{what}: {vertex:?} is a piece of {source:?}");
            };
            let gap = data.position.distance_to(&input.vertices[v].position);
            assert!(gap < 1e-9, "{what}: {vertex:?} is {gap} from {v:?}");
        }
    }
    for (edge, data) in result.edges.iter() {
        for source in sources(edge.into()) {
            let EntityHandle::Edge(e) = source else {
                panic!("{what}: {edge:?} is a piece of {source:?}");
            };
            let curve = data.curve.as_ref().unwrap();
            let middle = curve.geometry.point_at(0.5 * (curve.t_start + curve.t_end));
            let of = input.edges[e].curve.as_ref().unwrap();
            let gap = (0..=1000)
                .map(|k| of.t_start + f64::from(k) / 1000.0 * (of.t_end - of.t_start))
                .map(|t| of.geometry.point_at(t).distance_to(&middle))
                .fold(f64::INFINITY, f64::min);
            assert!(gap < 1e-2, "{what}: {edge:?} is {gap} from {e:?}");
        }
    }
}

/// Every input face is still there, in one piece or more; every other
/// face was made from exactly the entities `made` lists, all of them
/// spoken for; no entity is left without an answer.
fn assert_faces(what: &str, input: &BRep, result: &BRep, made: &[EntityHandle]) {
    let unstated = result.unstated(&[input]);
    assert!(unstated.is_empty(), "{what}: unstated {unstated:?}");
    let mut kept = HashSet::new();
    let mut causes = HashSet::new();
    for face in result.faces.keys() {
        match result.origin(face.into()) {
            Origin::Piece(of) => {
                assert_eq!(of.len(), 1, "{what}: {face:?} is a piece of {of:?}");
                assert!(kept.insert(of[0].entity), "{what}: {:?} twice", of[0]);
            }
            Origin::From(of) => {
                for source in &of {
                    assert!(
                        made.contains(&source.entity),
                        "{what}: {face:?} from {source:?}"
                    );
                }
                causes.extend(of.into_iter().map(|s| s.entity));
            }
            other => panic!("{what}: {face:?} is {other:?}"),
        }
    }
    assert_eq!(kept.len(), input.faces.len(), "{what}: faces kept");
    assert_boundaries(what, input, result);
    let made: HashSet<EntityHandle> = made.iter().copied().collect();
    assert_eq!(causes, made, "{what}: what the new faces were made from");
}

#[test]
fn a_strip_comes_from_its_edge_and_its_supports_stay_themselves() {
    let cube = BRep::unit_cube().expect("cube");
    let edge = cube.edges.keys().next().expect("edge");
    let round = fillet(&cube, &[edge], 0.1).brep;
    assert_faces("fillet", &cube, &round, &[edge.into()]);
    // The support a chamfer used to serve as a new face (PK-1000).
    let bevel = chamfer(&cube, &[edge], 0.1).brep;
    assert_faces("chamfer", &cube, &bevel, &[edge.into()]);
}

#[test]
fn a_corner_comes_from_its_vertex() {
    let cube = BRep::unit_cube().expect("cube");
    let (vertex, edges) = corner(&cube);
    let mut made: Vec<EntityHandle> = edges.iter().map(|&e| e.into()).collect();
    made.push(vertex.into());
    let round = fillet(&cube, &edges, 0.1).brep;
    let of_vertex = |f| {
        let of = Origin::From(vec![cube.source(vertex)]);
        round.origin(EntityHandle::Face(f)) == of
    };
    assert!(
        round.faces.keys().any(of_vertex),
        "a face for the corner alone"
    );
    assert_faces("corner", &cube, &round, &made);
}

#[test]
fn a_rim_of_edges_comes_from_each_of_them() {
    let cube = BRep::unit_cube().expect("cube");
    let top = cube
        .vertices
        .values()
        .map(|v| v.position.z)
        .fold(f64::MIN, f64::max);
    let at_top = |v: VertexHandle| cube.vertices[v].position.z == top;
    let rim: Vec<EdgeHandle> = cube
        .edges
        .keys()
        .filter(|&e| {
            cube.edge_vertices(e)
                .is_some_and(|(a, b)| at_top(a) && at_top(b))
        })
        .collect();
    assert_eq!(rim.len(), 4);
    let made: Vec<EntityHandle> = rim.iter().map(|&e| e.into()).collect();
    assert_faces(
        "rim of edges, fillet",
        &cube,
        &fillet(&cube, &rim, 0.05).brep,
        &made,
    );
    assert_faces(
        "rim of edges, chamfer",
        &cube,
        &chamfer(&cube, &rim, 0.05).brep,
        &made,
    );
}

#[test]
fn a_closed_rim_comes_from_its_edge() {
    let rod = BRep::cylinder(1.0, 2.0).expect("cylinder");
    let rim = rod
        .edges
        .keys()
        .find(|&e| {
            let (a, b) = rod.edge_vertices(e).expect("ends");
            a == b
        })
        .expect("a rim");
    let round = fillet(&rod, &[rim], 0.2).brep;
    assert_faces("rim fillet", &rod, &round, &[rim.into()]);
    let bevel = chamfer(&rod, &[rim], 0.2).brep;
    assert_faces("rim chamfer", &rod, &bevel, &[rim.into()]);
}

#[test]
fn a_removed_fillet_leaves_the_faces_it_joined() {
    let cube = BRep::unit_cube().expect("cube");
    let edge = cube.edges.keys().next().expect("edge");
    let round = fillet(&cube, &[edge], 0.1).brep;
    let strip = round
        .faces
        .keys()
        .find(|&f| matches!(round.origin(f.into()), Origin::From(_)))
        .expect("the strip");
    let back = unfillet_face(&round, strip).expect("removes");
    assert!(back.unstated(&[&round]).is_empty());
    let mut of: Vec<EntityHandle> = Vec::new();
    for face in back.faces.keys() {
        match back.origin(face.into()) {
            Origin::Piece(sources) => of.extend(sources.iter().map(|s| s.entity)),
            other => panic!("{face:?} is {other:?}"),
        }
    }
    assert_eq!(of.len(), 6, "one source each");
    assert!(!of.contains(&strip.into()), "nothing of the strip is left");
}
