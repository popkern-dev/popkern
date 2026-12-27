//! Contacts are named (PK-1160, naming scheme 6).
//!
//! A ball resting on a cube, united under the general policy, touches
//! its top at a point inside both faces: the glued body holds the
//! contact as a vertex loop of each face, one vertex with no edges.
//! Scheme 5 named the pieces before the glue and left that vertex
//! unnamed (and an edge split at a contact, the piece the split made);
//! a reference to the contact had nothing to hold. Scheme 6 names a
//! general result after the glue and names an edgeless contact by the
//! faces it lies on, so the name survives the ball moving across the
//! face. A tree recorded under scheme 5 replays under it, unchanged.

use popkern_bool::{BoolOperation, BoolOptions, NonManifoldPolicy, boolean_bodies_by_matching};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::naming::{EntityName, Minting, OperationId, RoleCategory};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, VertexHandle};

const GENERAL: BoolOptions = BoolOptions {
    non_manifold: NonManifoldPolicy::General,
    fit: popkern_bool::Fit::Resolution,
};

/// A ball of radius `r` turned so no pole or seam lies at its bottom,
/// its bottom at `(x, y, z)`.
fn ball(r: f64, at: (f64, f64, f64)) -> BRep {
    let turn =
        Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
            .expect("axis");
    BRep::sphere(r)
        .and_then(|b| b.transform(&turn))
        .and_then(|b| b.transform(&Transform3::translation(at.0, at.1, at.2 + r)))
        .expect("ball")
}

/// `body` with every face, edge and vertex named by operation `op`, in
/// slot order, as a feature tree names a primitive.
fn named(mut body: BRep, op: u64) -> BRep {
    use popkern_core::naming::EntityRole;
    let mint = |pool: &mut popkern_core::naming::NamePool, i: usize| {
        pool.intern(
            EntityName {
                operation: OperationId(op),
                role: EntityRole {
                    category: RoleCategory::Generated,
                    index: i as u32,
                },
                ancestors: Vec::new(),
            },
            None,
        )
    };
    let faces: Vec<_> = body.faces.keys().collect();
    for (i, f) in faces.into_iter().enumerate() {
        body.faces[f].name = Some(mint(&mut body.name_pool, i));
    }
    let edges: Vec<_> = body.edges.keys().collect();
    for (i, e) in edges.into_iter().enumerate() {
        body.edges[e].name = Some(mint(&mut body.name_pool, 100 + i));
    }
    let vertices: Vec<_> = body.vertices.keys().collect();
    for (i, v) in vertices.into_iter().enumerate() {
        body.vertices[v].name = Some(mint(&mut body.name_pool, 200 + i));
    }
    body
}

/// The one body a general union of `a` and `b` serves, named by matching.
fn united(
    operation: BoolOperation,
    a: BRep,
    b: BRep,
    options: &BoolOptions,
    minting: Minting,
) -> Result<BRep, popkern_bool::BoolError> {
    let mut bodies = boolean_bodies_by_matching(operation, a, b, options, minting)?;
    assert_eq!(bodies.len(), 1, "one general body");
    Ok(bodies.remove(0))
}

fn ball_on_cube(x: f64, y: f64, scheme: u32) -> BRep {
    let _tol = Tolerance::default();
    let cube = named(BRep::unit_cube().expect("cube"), 1);
    let minting = Minting::new(OperationId(7)).by_scheme(scheme);
    united(
        BoolOperation::Union,
        cube,
        named(ball(0.25, (x, y, 1.0)), 2),
        &GENERAL,
        minting,
    )
    .expect("general union")
}

/// The vertex of the body's vertex loops (the contact).
fn contact(body: &BRep) -> VertexHandle {
    let loops = body.vertex_loops();
    assert!(!loops.is_empty(), "no vertex loop");
    assert!(
        loops.iter().all(|&(_, v)| v == loops[0].1),
        "one contact vertex"
    );
    loops[0].1
}

/// A vertex's name with its ancestors spelled out, comparable across
/// bodies (pool ids are not).
fn spelled(body: &BRep, v: VertexHandle) -> Option<(RoleCategory, u32, Vec<EntityName>)> {
    let name = body.name_pool.get(body.vertices[v].name?)?;
    let ancestors = name
        .ancestors
        .iter()
        .map(|&id| body.name_pool.get(id).cloned())
        .collect::<Option<Vec<_>>>()?;
    Some((name.role.category, name.role.index, ancestors))
}

fn unnamed(body: &BRep) -> (usize, usize, usize) {
    (
        body.vertices.values().filter(|v| v.name.is_none()).count(),
        body.edges.values().filter(|e| e.name.is_none()).count(),
        body.faces.values().filter(|f| f.name.is_none()).count(),
    )
}

#[test]
fn a_point_contact_is_named_by_the_faces_it_lies_on() {
    let body = ball_on_cube(0.5, 0.5, 6);
    assert!(body.validate_all().is_empty());
    assert_eq!(unnamed(&body), (0, 0, 0), "every entity named");
    let v = contact(&body);
    let (category, index, ancestors) = spelled(&body, v).expect("named contact");
    assert_eq!((category, index), (RoleCategory::Contact, 0));
    // Its ancestors are the names of the faces holding it: the cube's
    // top and the ball's face, nothing else.
    let mut holding: Vec<EntityName> = body
        .vertex_loops()
        .into_iter()
        .map(|(l, _)| body.loops[l].face)
        .filter_map(|f| body.name_pool.get(body.faces[f].name?).cloned())
        .collect();
    holding.sort_by_key(|n| format!("{n:?}"));
    let mut got = ancestors.clone();
    got.sort_by_key(|n| format!("{n:?}"));
    assert_eq!(got, holding);
    assert_eq!(got.len(), 2);

    // The ball moved across the top: the same contact, the same name.
    for (x, y) in [(0.3, 0.6), (0.7, 0.35)] {
        let moved = ball_on_cube(x, y, 6);
        assert_eq!(
            spelled(&moved, contact(&moved)),
            Some((category, index, ancestors.clone())),
            "ball at ({x}, {y})"
        );
    }
}

#[test]
fn a_tree_recorded_under_scheme_five_names_as_it_did() {
    // Scheme 5 named the pieces before the glue: the contact vertex
    // has no name, everything else does, as before.
    let body = ball_on_cube(0.5, 0.5, 5);
    assert!(body.vertices[contact(&body)].name.is_none());
    assert_eq!(unnamed(&body), (1, 0, 0));
}

#[test]
fn a_contact_on_an_edge_names_the_edge_pieces_too() {
    // Two balls touching where one's seam passes: the seam is split at
    // the contact, and the piece the split made is named with the rest
    // (scheme 5 left it unnamed), as is the contact, a junction of the
    // seam's pieces. Through the bodies entry point, as history calls.
    let _tol = Tolerance::default();
    let turn =
        Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
            .expect("axis");
    let one = || {
        BRep::sphere(1.0)
            .and_then(|b| b.transform(&turn))
            .expect("ball")
    };
    let other = one()
        .transform(&Transform3::translation(2.0, 0.0, 0.0))
        .expect("moved");
    for (scheme, want) in [(6, (0, 0, 0)), (5, (1, 1, 0))] {
        let minting = Minting::new(OperationId(3)).by_scheme(scheme);
        let bodies = boolean_bodies_by_matching(
            BoolOperation::Union,
            one(),
            other.clone(),
            &GENERAL,
            minting,
        )
        .expect("general union");
        assert_eq!(bodies.len(), 1);
        assert!(bodies[0].validate_all().is_empty());
        assert_eq!(unnamed(&bodies[0]), want, "scheme {scheme}");
    }
}

/// A rod lying along the cube's top, united under the general policy:
/// the glued body holds the contact curve as an edge every piece uses (a
/// ring of four fins). Scheme 7 names it a contact, by the faces it lies
/// on; a tree recorded under scheme 6 names it as it did, an
/// intersection of those faces (tangency design §4.8, W3.7). Turned
/// about its axis, the rod's seam is off the line, so no construction
/// record carries it: the general glue completes construction's touches
/// by detection (`glue_touching_with`), and glued only at the rims
/// before.
#[test]
fn a_contact_curve_is_named_a_contact_under_scheme_seven() {
    let _tol = Tolerance::default();
    for (scheme, want) in [(7, RoleCategory::Contact), (6, RoleCategory::Intersection)] {
        let cube = named(BRep::unit_cube().expect("cube"), 1);
        // Turned about its axis so its seam is off the contact line (an
        // edge on the line descends from the seam, `Modified`).
        let rod = BRep::cylinder(0.25, 0.6)
            .and_then(|c| c.transform(&Transform3::rotation_z(0.7)))
            .and_then(|c| c.transform(&Transform3::rotation_y(std::f64::consts::FRAC_PI_2)))
            .and_then(|c| c.transform(&Transform3::translation(0.2, 0.5, 1.25)))
            .expect("rod");
        let minting = Minting::new(OperationId(7)).by_scheme(scheme);
        let body = united(BoolOperation::Union, cube, named(rod, 2), &GENERAL, minting)
            .expect("general union");
        let ring: Vec<_> = body
            .edges
            .keys()
            .filter(|&e| body.radial_fins(e).len() > 2)
            .collect();
        assert_eq!(ring.len(), 1, "scheme {scheme}: one contact edge");
        let name = body.edges[ring[0]]
            .name
            .and_then(|id| body.name_pool.get(id).cloned())
            .expect("named");
        assert_eq!(name.role.category, want, "scheme {scheme}");
        // Its ancestors are the names of the faces holding it (the top,
        // and the rod's face, split along the line from rim to rim).
        let mut holding: Vec<_> = body
            .radial_fins(ring[0])
            .into_iter()
            .filter_map(|h| body.fin_face(h))
            .filter_map(|f| body.faces[f].name)
            .collect();
        holding.sort_by_key(|n| n.0);
        holding.dedup_by_key(|n| n.0);
        let mut got = name.ancestors.clone();
        got.sort_by_key(|n| n.0);
        assert_eq!(got, holding, "scheme {scheme}: the faces it lies on");
    }
}
