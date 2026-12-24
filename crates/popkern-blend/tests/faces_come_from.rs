//! Every face a blend serves says where it came from (PK-1426): a
//! fillet's or bevel's of the edge it rounds, a corner's of the vertex it
//! covers, and a face the blend only trimmed is still that face.

use std::collections::HashSet;

use popkern_blend::unfillet::unfillet_face;
use popkern_blend::{
    BlendResult, ChamferKind, ChamferOptions, ChamferSpec, FilletOptions, FilletRadius, FilletSpec,
    chamfer_edges, fillet_edges,
};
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
    fillet_edges(body, &specs, &FilletOptions::default(), None).expect("fillets")
}

fn chamfer(body: &BRep, edges: &[EdgeHandle], distance: f64) -> BlendResult {
    let specs: Vec<ChamferSpec> = edges
        .iter()
        .map(|&edge| ChamferSpec {
            edge,
            kind: ChamferKind::Equal(distance),
        })
        .collect();
    chamfer_edges(body, &specs, &ChamferOptions::default(), None).expect("chamfers")
}

/// A corner of `body` and the edges that meet there.
fn corner(body: &BRep) -> (VertexHandle, Vec<EdgeHandle>) {
    let vertex = body.vertices.keys().next().expect("a corner");
    let ends = |e: &EdgeHandle| body.edge_vertices(*e).expect("ends");
    let edges = body.edges.keys();
    let meet = edges.filter(|e| ends(e).0 == vertex || ends(e).1 == vertex);
    (vertex, meet.collect())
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
