// Structural lint marker: this file is test code, included via #[path] under #[cfg(test)].

use super::*;
use crate::topology::{EdgeHandle, FaceHandle, HalfEdgeHandle};
use popkern_math::hash::FastHashMap;

fn cube() -> BRep {
    BRep::unit_cube().expect("cube")
}

/// A cube being edited, and the cube it was.
fn begun() -> (BRep, BRep) {
    let before = cube();
    let mut work = before.clone();
    work.begin_history();
    (before, work)
}

fn piece(body: &BRep, entity: impl Into<EntityHandle>) -> Origin {
    Origin::Piece(vec![body.source(entity)])
}

/// Two fins of `face` a diagonal apart.
fn diagonal(body: &BRep, face: FaceHandle) -> (HalfEdgeHandle, HalfEdgeHandle) {
    let first = body.loops[body.faces[face].outer_loop].half_edge;
    let next = body.half_edges[first].next;
    (first, body.half_edges[next].next)
}

#[test]
fn an_untouched_body_is_its_own_pieces() {
    let (before, work) = begun();
    let history = work.history_of(&[&before]);
    assert!(history.unstated.is_empty() && history.deleted.is_empty());
    for (entity, origin) in &history.origins {
        assert_eq!(*origin, piece(&before, *entity));
    }
    assert_eq!(history.origins.len(), 8 + 12 + 6);
}

#[test]
fn a_split_face_is_two_pieces_and_joining_them_restores_it() {
    let (before, mut work) = begun();
    let face = work.faces.keys().next().expect("face");
    let (a, b) = diagonal(&work, face);
    let made = work.mef(a, b).expect("mef");
    assert_eq!(work.origin(made.face.into()), piece(&before, face));
    assert_eq!(work.origin(face.into()), piece(&before, face));
    assert_eq!(work.origin(made.edge.into()), Origin::Between);
    work.kef(made.half_edge).expect("kef");
    let history = work.history_of(&[&before]);
    assert!(history.deleted.is_empty(), "{:?}", history.deleted);
}

#[test]
fn a_face_joined_from_two_is_a_piece_of_both() {
    let (before, mut work) = begun();
    let edge = work.edges.keys().next().expect("edge");
    let fin = work.edges[edge].half_edge;
    let mate = work.half_edges[fin].mate().expect("mate");
    let face_of = |b: &BRep, h: HalfEdgeHandle| b.loops[b.half_edges[h].loop_].face;
    let (kept, gone) = (face_of(&work, fin), face_of(&work, mate));
    work.kef(fin).expect("kef");
    assert_eq!(
        work.origin(kept.into()),
        Origin::Piece(vec![before.source(kept), before.source(gone)])
    );
    let history = work.history_of(&[&before]);
    assert_eq!(history.deleted, vec![(0, edge.into())]);
}

#[test]
fn a_split_edge_is_two_pieces_with_a_vertex_between() {
    let (before, mut work) = begun();
    let edge = work.edges.keys().next().expect("edge");
    let split = work.split_edge(edge, 0.5).expect("split");
    let pieces: Vec<EdgeHandle> = work
        .edges
        .keys()
        .filter(|&e| work.origin(e.into()) == piece(&before, edge))
        .collect();
    assert_eq!(pieces.len(), 2);
    assert_eq!(work.origin(split.vertex.into()), Origin::Between);
    assert!(work.history_of(&[&before]).unstated.is_empty());
}

#[test]
fn a_face_given_another_surface_must_be_stated_again() {
    let (before, mut work) = begun();
    let mut faces = work.faces.keys();
    let (face, other) = (faces.next().expect("face"), faces.next().expect("face"));
    let own = work.faces[face].surface.clone();
    work.set_face_surface(face, own);
    assert_eq!(work.origin(face.into()), piece(&before, face), "the same");
    let surface = work.faces[other].surface.clone();
    work.set_face_surface(face, surface);
    let history = work.history_of(&[&before]);
    assert_eq!(history.unstated, vec![face.into()]);
    assert_eq!(history.deleted, vec![(0, face.into())]);
    let edge = work.edges.keys().next().expect("edge");
    work.made_from(face, [edge.into()]);
    assert_eq!(
        work.origin(face.into()),
        Origin::From(vec![before.source(edge)])
    );
}

#[test]
fn a_dropped_trial_leaves_nothing() {
    let (before, mut work) = begun();
    let face = work.faces.keys().next().expect("face");
    let mut trial = work.clone();
    let (a, b) = diagonal(&trial, face);
    trial.mef(a, b).expect("mef");
    drop(trial);
    let (_, origins): (Vec<_>, Vec<_>) = work.history_of(&[&before]).origins.into_iter().unzip();
    assert_eq!(origins.len(), 26);
    // A declined operator leaves the body as it was, history and all.
    assert!(work.mef(a, a).is_err());
    assert_eq!(work.history_of(&[&before]).origins.len(), 26);
}

#[test]
fn a_step_is_followed_to_the_bodies_the_steps_began_with() {
    let (before, mut first) = begun();
    let face = first.faces.keys().next().expect("face");
    let (a, b) = diagonal(&first, face);
    let half = first.mef(a, b).expect("mef").face;
    let mut second = first.clone();
    second.begin_history();
    let (a, b) = {
        let start = second.loops[second.faces[half].outer_loop].half_edge;
        (start, start)
    };
    assert!(second.mef(a, b).is_err());
    let edge = second.edges.keys().next().expect("edge");
    second.split_edge(edge, 0.5).expect("split");
    let unread = second.history_of(&[&before]);
    assert!(!unread.unstated.is_empty(), "a step nobody followed shows");
    second.follow_history(&first.step());
    let history = second.history_of(&[&before]);
    assert!(history.unstated.is_empty(), "{:?}", history.unstated);
    assert_eq!(second.origin(half.into()), piece(&before, face));
}

#[test]
fn an_appended_body_is_pieces_of_the_other() {
    let (a, b) = (cube(), cube());
    let mut both = a.clone();
    both.begin_history();
    let map = both.append_body(&b);
    let history = both.history_of(&[&a, &b]);
    assert!(history.unstated.is_empty() && history.deleted.is_empty());
    for (&old, &new) in &map.faces {
        assert_eq!(both.origin(new.into()), piece(&b, old));
    }
}

/// Random splits and joins of faces and edges, each entity's origin
/// tracked here on the side by sets of the entities it covers.
#[test]
fn random_edits_agree_with_a_separate_tally() {
    for seed in 1..=24u64 {
        let (before, mut work) = begun();
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mut pick = move |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % n as u64) as usize
        };
        let mut faces: FastHashMap<FaceHandle, Vec<FaceHandle>> =
            work.faces.keys().map(|f| (f, vec![f])).collect();
        let mut edges: FastHashMap<EdgeHandle, Option<EdgeHandle>> =
            work.edges.keys().map(|e| (e, Some(e))).collect();
        for _ in 0..60 {
            match pick(3) {
                0 => {
                    let all: Vec<_> = work.edges.keys().collect();
                    let e = all[pick(all.len())];
                    let known: Vec<_> = all.clone();
                    if work.split_edge(e, 0.5).is_ok() {
                        let new = work.edges.keys().find(|k| !known.contains(k));
                        edges.insert(new.expect("new edge"), edges[&e]);
                    }
                }
                1 => {
                    let all: Vec<_> = work.faces.keys().collect();
                    let f = all[pick(all.len())];
                    let (a, b) = diagonal(&work, f);
                    if a != b
                        && let Ok(made) = work.mef(a, b)
                    {
                        faces.insert(made.face, faces[&f].clone());
                        edges.insert(made.edge, None);
                    }
                }
                _ => {
                    let all: Vec<_> = work.edges.keys().collect();
                    let e = all[pick(all.len())];
                    let fin = work.edges[e].half_edge;
                    let kept = work.loops[work.half_edges[fin].loop_].face;
                    if let Ok(gone) = work.kef(fin) {
                        let taken = faces.remove(&gone.removed_face).expect("tallied");
                        let own = faces.get_mut(&kept).expect("tallied");
                        for f in taken {
                            if !own.contains(&f) {
                                own.push(f);
                            }
                        }
                        edges.remove(&e);
                    }
                }
            }
        }
        assert!(work.history_of(&[&before]).unstated.is_empty());
        for (&f, of) in &faces {
            let of = of.iter().map(|&f| before.source(f)).collect();
            assert_eq!(work.origin(f.into()), Origin::Piece(of), "seed {seed}");
        }
        for (&e, of) in &edges {
            let expected = of.map_or(Origin::Between, |of| piece(&before, of));
            assert_eq!(work.origin(e.into()), expected, "seed {seed}");
        }
    }
}
