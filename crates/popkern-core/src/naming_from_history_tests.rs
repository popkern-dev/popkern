// Structural lint marker: this file is test code, included via #[path] under #[cfg(test)].

use super::*;
use crate::naming_resolve::{Resolution, ResolvedEntity, resolve_name};
use crate::topology::{EdgeHandle, FaceHandle, HalfEdgeHandle};

/// A cube with every entity named by operation 1.
fn named_cube() -> BRep {
    let mut cube = BRep::unit_cube().expect("cube");
    let before = BRep::new();
    cube = cube.as_made();
    name_from_history(&mut [&mut cube], &[&before], OperationId(1));
    cube
}

fn begun(before: &BRep) -> BRep {
    let mut work = before.clone();
    work.begin_history();
    work
}

fn name(body: &BRep, entity: impl Into<EntityHandle>) -> EntityName {
    let id = name_of(body, entity.into()).expect("a name");
    body.name_pool.get(id).expect("in the pool").clone()
}

fn ancestors(body: &BRep, entity: impl Into<EntityHandle>) -> Vec<EntityName> {
    let of = name(body, entity).ancestors;
    of.iter()
        .map(|&id| body.name_pool.get(id).expect("in the pool").clone())
        .collect()
}

fn renamed(result: &BRep, before: &BRep) -> usize {
    let same = |e: &EntityHandle| name_of(result, *e) == name_of(before, *e);
    result.entities().filter(|e| !same(e)).count()
}

fn all_apart(body: &BRep) {
    let names: FastHashSet<_> = body.entities().map(|e| name_of(body, e)).collect();
    assert!(!names.contains(&None), "an entity without a name");
    assert_eq!(names.len(), body.entities().count(), "a name used twice");
}

/// How many faces of `body` an older `name` finds.
fn faces_found(name: &EntityName, body: &BRep) -> usize {
    match resolve_name(name, body) {
        Resolution::Exact(ResolvedEntity::Face(_)) => 1,
        Resolution::Split(of) => of
            .iter()
            .filter(|e| matches!(e, ResolvedEntity::Face(_)))
            .count(),
        Resolution::Exact(_) | Resolution::NotFound => 0,
    }
}

/// Two fins of `face` a diagonal apart.
fn diagonal(body: &BRep, face: FaceHandle) -> (HalfEdgeHandle, HalfEdgeHandle) {
    let first = body.loops[body.faces[face].outer_loop].half_edge;
    let next = body.half_edges[first].next;
    (first, body.half_edges[next].next)
}

fn first_edge(body: &BRep) -> EdgeHandle {
    body.edges.keys().next().expect("an edge")
}

#[test]
fn a_new_body_is_named_throughout() {
    let cube = named_cube();
    all_apart(&cube);
    for e in cube.edges.keys() {
        let named = name(&cube, e);
        assert_eq!(named.role.category, RoleCategory::Intersection);
        assert_eq!(named.ancestors.len(), 2, "the faces it is between");
    }
    for v in cube.vertices.keys() {
        let named = name(&cube, v);
        assert_eq!(named.role.category, RoleCategory::Junction);
        assert_eq!(named.ancestors.len(), 3, "the edges meeting there");
    }
}

#[test]
fn an_untouched_body_keeps_every_name() {
    let before = named_cube();
    let mut work = begun(&before);
    name_from_history(&mut [&mut work], &[&before], OperationId(2));
    assert_eq!(renamed(&work, &before), 0);
    // A moved one too: nothing of it is another entity.
    let shift = crate::geometry::transform::Transform3::translation(3.0, 0.0, 0.0);
    let mut moved = before.transform(&shift).expect("moved");
    name_from_history(&mut [&mut moved], &[&before], OperationId(2));
    all_apart(&moved);
    let faces = |b: &BRep| b.faces.values().map(|f| f.name).collect::<FastHashSet<_>>();
    assert_eq!(faces(&moved), faces(&before));
}

#[test]
fn halves_of_a_face_are_that_face_modified() {
    let before = named_cube();
    let mut work = begun(&before);
    let face = work.faces.keys().next().expect("face");
    let (a, b) = diagonal(&work, face);
    let made = work.mef(a, b).expect("mef");
    name_from_history(&mut [&mut work], &[&before], OperationId(2));
    all_apart(&work);
    // The halves and the edge between them; the rest is as it was.
    assert_eq!(renamed(&work, &before), 3);
    for half in [face, made.face] {
        let named = name(&work, half);
        assert_eq!(named.operation, OperationId(2));
        assert_eq!(named.role.category, RoleCategory::Modified);
        assert_eq!(ancestors(&work, half), vec![name(&before, face)]);
    }
    let between = name(&work, made.edge);
    assert_eq!(between.role.category, RoleCategory::Intersection);
    assert_eq!(faces_found(&name(&before, face), &work), 2);
}

#[test]
fn a_split_edge_renames_what_it_bounds_and_nothing_else() {
    let before = named_cube();
    let mut work = begun(&before);
    let edge = first_edge(&work);
    let split = work.split_edge(edge, 0.5).expect("split");
    name_from_history(&mut [&mut work], &[&before], OperationId(2));
    all_apart(&work);
    // Two halves, the vertex between, and the two faces they bound.
    assert_eq!(renamed(&work, &before), 5);
    let junction = name(&work, split.vertex);
    assert_eq!(junction.role.category, RoleCategory::Junction);
    assert_eq!(junction.ancestors.len(), 2);
}

#[test]
fn what_is_made_from_an_edge_is_named_by_it() {
    let before = named_cube();
    let mut work = begun(&before);
    let edge = first_edge(&work);
    let face = work.faces.keys().next().expect("face");
    work.made_from(face, [edge.into()]);
    name_from_history(&mut [&mut work], &[&before], OperationId(2));
    let named = name(&work, face);
    assert_eq!(named.role.category, RoleCategory::Generated);
    assert_eq!(ancestors(&work, face), vec![name(&before, edge)]);
}

#[test]
fn a_history_said_wrong_names_wrong() {
    // The control: a split that did not say so leaves its new half a
    // face of nothing, and the old face's name finds one half of two.
    let before = named_cube();
    let mut work = begun(&before);
    let face = work.faces.keys().next().expect("face");
    let (a, b) = diagonal(&work, face);
    let made = work.mef(a, b).expect("mef");
    work.set_origin(made.face, Origin::New);
    name_from_history(&mut [&mut work], &[&before], OperationId(2));
    assert_eq!(faces_found(&name(&before, face), &work), 1);
}

#[test]
fn a_tool_with_the_targets_own_names_keeps_them_apart() {
    let before = named_cube();
    let tool = begun(&before);
    let mut work = begun(&before);
    let both = |f: FaceHandle| Origin::Piece(vec![before.source(f), tool.source(f)]);
    let face = work.faces.keys().next().expect("face");
    let of_tool = work.faces.keys().nth(1).expect("face");
    work.set_origin(face, both(face));
    work.set_origin(of_tool, Origin::Piece(vec![tool.source(of_tool)]));
    name_from_history(&mut [&mut work], &[&before, &tool], OperationId(2));
    all_apart(&work);
    assert_eq!(name(&work, of_tool).role.category, RoleCategory::Modified);
    assert_eq!(ancestors(&work, face), vec![name(&before, face)]);
}

#[test]
fn bodies_of_one_operation_share_no_name() {
    let before = named_cube();
    let (mut one, mut two) = (begun(&before), begun(&before));
    name_from_history(&mut [&mut one, &mut two], &[&before], OperationId(2));
    let names = |b: &BRep| {
        b.entities()
            .map(|e| name_of(b, e))
            .collect::<FastHashSet<_>>()
    };
    assert!(names(&one).is_disjoint(&names(&two)));
    all_apart(&one);
    all_apart(&two);
}
