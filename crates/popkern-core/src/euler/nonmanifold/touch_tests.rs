use super::super::NonManifoldCounts;
use super::*;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::transform::Transform3;
use crate::tolerance::Tolerance;
use crate::topology::BodyKind;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn assert_valid(body: &BRep, what: &str) {
    let errors = body.validate_all();
    assert!(errors.is_empty(), "{what}: {errors:?}");
}

fn placed(body: BRep, t: Transform3) -> BRep {
    body.transform(&t).expect("placed")
}

/// `body` moved by each of `steps` in turn.
fn moved(body: BRep, steps: &[Transform3]) -> BRep {
    steps.iter().fold(body, |b, t| placed(b, *t))
}

fn cube_at(x: f64, y: f64, z: f64) -> BRep {
    placed(
        BRep::unit_cube().expect("cube"),
        Transform3::translation(x, y, z),
    )
}

/// The unit cube with `other` appended beside it.
fn with(other: &BRep) -> BRep {
    let mut body = cube_at(0.0, 0.0, 0.0);
    body.append_body(other);
    body
}

fn region_volumes_sum(body: &BRep) -> usize {
    body.regions
        .keys()
        .filter(|&r| body.region_kind(r) == Some(crate::topology::RegionKind::Solid))
        .count()
}

/// Two cubes sharing an edge: their coincident vertices and edge glue
/// into one general body, nothing imprinted.
#[test]
fn cubes_on_an_edge_glue_from_geometry() {
    let mut body = with(&cube_at(1.0, 1.0, 0.0));
    let before = NonManifoldCounts::of(&body);
    let done = body.glue_touching().expect("glue");
    assert_eq!(done.imprinted, 0);
    assert_eq!((done.glued.vertices, done.glued.edges), (2, 1));
    let after = NonManifoldCounts::of(&body);
    assert_eq!(after.vertices, before.vertices - 2);
    assert_eq!(after.edges, before.edges - 1);
    assert_eq!(body.body_kind(), BodyKind::General);
    assert_eq!(region_volumes_sum(&body), 2);
    assert_valid(&body, "cubes on an edge");
}

/// A cube standing on its edge across the unit cube's top face: the
/// face's edges split under the edge's ends, the face imprinted along
/// it, and the edge glued into a ring of four.
#[test]
fn an_edge_across_a_face_is_imprinted_and_glued() {
    let standing = moved(
        BRep::unit_cube().expect("cube"),
        &[
            Transform3::translation(0.0, -0.5, -0.5),
            Transform3::rotation_x(std::f64::consts::FRAC_PI_4),
            Transform3::translation(0.0, 0.5, 1.0 + std::f64::consts::FRAC_1_SQRT_2),
        ],
    );
    let mut body = with(&standing);
    let faces = body.faces.len();
    let done = body.glue_touching().expect("glue");
    assert_eq!(done.curves, 1, "{done:?}");
    assert_eq!(done.edges_split, 2, "{done:?}");
    assert_eq!(done.imprinted, 1, "{done:?}");
    assert_eq!(done.glued.edges, 1, "{done:?}");
    assert_eq!(body.faces.len(), faces + 1);
    assert!(body.edges.keys().any(|e| body.radial_fins(e).len() == 4));
    assert_eq!(body.body_kind(), BodyKind::General);
    assert_valid(&body, "edge across a face");
}

/// A rod lying on the top face away from its edges: the tangent ruling
/// ends on the face's interior (vertex loops joined into a slit) and on
/// the rod's cap circles (the side face split along the ruling).
#[test]
fn a_rod_lying_on_a_face_touches_along_a_slit() {
    let rod = moved(
        BRep::cylinder(0.25, 0.6).expect("rod"),
        &[
            Transform3::rotation_y(std::f64::consts::FRAC_PI_2),
            Transform3::translation(0.2, 0.5, 1.25),
        ],
    );
    let mut body = with(&rod);
    let done = body.glue_touching().expect("glue");
    assert_eq!(done.curves, 1, "{done:?}");
    assert_eq!(done.vertex_loops, 2, "{done:?}");
    assert_eq!(done.glued.edges, 1, "{done:?}");
    assert!(body.edges.keys().any(|e| body.radial_fins(e).len() == 4));
    assert!(body.faces.values().any(|f| f.inner_loops.len() == 1));
    assert_eq!(body.body_kind(), BodyKind::General);
    assert_valid(&body, "rod on a face");
}

/// A ball resting on the top face: a vertex loop on each face, glued.
#[test]
fn a_ball_resting_on_a_face_touches_at_a_vertex() {
    // Tilted, so the sphere's pole is off the contact and its face
    // needs a vertex loop too.
    let ball = moved(
        BRep::sphere(0.3).expect("ball"),
        &[
            Transform3::rotation_x(0.7),
            Transform3::translation(0.5, 0.4, 1.3),
        ],
    );
    let mut body = with(&ball);
    let done = body.glue_touching().expect("glue");
    assert_eq!(done.points, 1, "{done:?}");
    assert_eq!(done.glued.vertices, 1, "{done:?}");
    assert_eq!(body.vertex_loops().len(), 2);
    assert_eq!(body.body_kind(), BodyKind::General);
    assert_valid(&body, "ball on a face");
}

/// Pieces apart touch nowhere: nothing found, the body unchanged
/// (negative control).
#[test]
fn pieces_apart_are_left_alone() {
    let mut body = with(&cube_at(1.5, 0.0, 0.0));
    let before = NonManifoldCounts::of(&body);
    let done = body.glue_touching().expect("glue");
    assert_eq!(done, TouchGlue::default());
    assert_eq!(NonManifoldCounts::of(&body), before);
}

/// A rod as wide as the cube lying on its top face, its seam on the
/// contact line, near the origin, far from it and at a hundredth scale
/// (where the trim classifier's band is ten tolerances wide): one contact curve
/// between two points (the seam lies along the ruling, so no run end
/// may slide along it; the cap circles graze the side faces' top edges,
/// which is no contact curve), imprinted on the top face and glued.
#[test]
fn a_rod_on_its_seam_touches_along_one_curve_near_and_far() {
    for shift in [
        Transform3::identity(),
        Transform3::translation(1.0e2, -2.0e2, 3.0e2),
        Transform3::scale_uniform(1.0e-2),
    ] {
        let rod = moved(
            BRep::cylinder(0.5, 1.0).expect("rod"),
            &[
                Transform3::rotation_y(std::f64::consts::FRAC_PI_2),
                Transform3::translation(0.0, 0.5, 1.5),
                shift,
            ],
        );
        let mut body = placed(cube_at(0.0, 0.0, 0.0), shift);
        body.append_body(&rod);
        let done = body.glue_touching().expect("glue");
        assert_eq!((done.points, done.curves), (2, 1), "{done:?}");
        assert_eq!((done.imprinted, done.glued.edges), (1, 1), "{done:?}");
        assert_eq!(body.body_kind(), BodyKind::General);
        assert_valid(&body, "rod on its seam");
    }
}

/// Two rods on a ruling, touching exactly and overlapping by half the
/// tolerance, each turned about its axis or not: one contact curve
/// imprinted and glued. Overlapping, the glued edge sat on the overlap's
/// midline, the faces parallel there and 5e-7 apart, and the radial
/// order's first probe, 1e-5 out, read the overlap's order: the glue
/// declined `RegionConflict` (the wedge between the rods' fins in both
/// solids). Ties are now probed beyond the lens their faces can enclose.
#[test]
fn rods_on_a_ruling_glue_touching_or_overlapping_within_the_tolerance() {
    let half = -0.5 * tol().linear();
    for (gap, turn) in [(0.0, 0.0), (half, 0.0), (0.0, 0.7), (half, 0.7)] {
        let a = moved(
            BRep::cylinder(0.8, 2.0).expect("a"),
            &[Transform3::rotation_z(turn)],
        );
        let b = moved(
            BRep::cylinder(1.2, 2.5).expect("b"),
            &[
                Transform3::rotation_z(turn),
                Transform3::translation(2.0 + gap, 0.0, -0.25),
            ],
        );
        let mut body = a;
        body.append_body(&b);
        let done = body
            .glue_touching()
            .unwrap_or_else(|e| panic!("gap {gap} turn {turn}: {e}"));
        assert_eq!(
            (done.curves, done.glued.edges),
            (1, 1),
            "gap {gap} turn {turn}"
        );
        assert_eq!(body.body_kind(), BodyKind::General);
        assert_valid(&body, &format!("gap {gap} turn {turn}"));
    }
}

/// A torus lying on the cube's top touches it along a circle. Marked
/// from that circle (`mark_contact_curve`, the boolean's contact reading
/// for a tangent record), it goes in as two halves: the first a slit
/// between two vertex loops of the top, the second closing that hole into
/// a disc face (the imprint declined "both ends lie on one hole"); the
/// torus holds it along its patches' edges already. The body validates.
#[test]
fn a_closed_contact_curve_imprints_a_disc() {
    let (major, minor) = (0.25, 0.1);
    let torus = moved(
        BRep::torus(major, minor).expect("torus"),
        &[Transform3::translation(0.5, 0.5, 1.0 + minor)],
    );
    let mut body = with(&torus);
    let faces_before = body.faces.len();
    let circle = crate::geometry::curve::CurveOnEdge {
        geometry: crate::geometry::curve::CurveGeometry::Circle {
            center: crate::geometry::Point3::new(0.5, 0.5, 1.0),
            normal: crate::geometry::Vec3::new(0.0, 0.0, 1.0),
            radius: major,
        },
        t_start: 0.0,
        t_end: std::f64::consts::TAU,
    };
    let made = body.mark_contact_curve(&circle).expect("marked");
    assert!(made >= 1, "{made} edges imprinted");
    assert!(
        body.faces.len() > faces_before,
        "the top closed into a disc"
    );
    assert_valid(&body, "torus on the top");
}

/// A rod spanning the cube's top, its caps flush with the cube's sides,
/// the scene turned in space and the rod about its axis: one contact
/// curve between the top's edges, glued. Turned in space, the cube's top
/// edge resting on the rod found its touch by the root of C' · N 3.6e-6
/// from the curve's exact end, a second point: unturned about its axis
/// the glue split the rod's cap circle 4e-6 from its vertex and
/// declined, turned the glued ring's order was ambiguous. A touch within
/// a known contact's band now adopts it, and edge touches are found
/// after the curves and vertices.
#[test]
fn a_rod_spanning_a_turned_cube_glues_along_one_curve() {
    let rot = Transform3::rotation_around_axis(
        crate::geometry::Point3::new(0.3, -0.2, 0.1),
        crate::geometry::Vec3::new(1.0, 2.0, 3.0),
        0.37,
    )
    .expect("rotation");
    for turn in [0.0, 0.4, 0.7, 2.0] {
        let rod = moved(
            BRep::cylinder(0.5, 1.0).expect("rod"),
            &[
                Transform3::rotation_z(turn),
                Transform3::rotation_y(std::f64::consts::FRAC_PI_2),
                Transform3::translation(0.0, 0.5, 1.5),
                rot,
            ],
        );
        let mut body = placed(cube_at(0.0, 0.0, 0.0), rot);
        body.append_body(&rod);
        let done = body
            .glue_touching()
            .unwrap_or_else(|e| panic!("turn {turn}: {e}"));
        assert_eq!((done.points, done.curves), (2, 1), "turn {turn}");
        assert_valid(&body, &format!("turn {turn}"));
    }
}

/// A ball filling a ring torus's hole, glued at a construction's contact
/// curves: the equator clipped to the ring's quarters, each a hair short of
/// the ring's vertices and one of them with a stretch left out. The ring's
/// own edges are the contact. Recorded failing state: the ball was cut along
/// an arc the ring was not glued to, one face with a slit in it (corpus TS-K
/// 14252).
#[test]
fn a_ball_in_a_rings_hole_is_cut_along_the_rings_edges() {
    use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
    let mut body = BRep::torus(1.6, 0.6).expect("torus");
    body.append_body(&placed(
        BRep::sphere(1.0).expect("ball"),
        Transform3::rotation_z(0.3),
    ));
    let quarter = std::f64::consts::FRAC_PI_2;
    let run = |t_start: f64, t_end: f64| CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center: crate::geometry::Point3::new(0.0, 0.0, 0.0),
            normal: crate::geometry::Vec3::new(0.0, 0.0, 1.0),
            radius: 1.0,
        },
        t_start,
        t_end,
    };
    let short = 6e-9;
    let given = [
        run(short, quarter - short),
        run(quarter + short, 1.4 * quarter),
        run(1.5 * quarter, 2.0 * quarter - short),
        run(2.0 * quarter + short, 3.0 * quarter - short),
        run(3.0 * quarter + short, 4.0 * quarter - short),
    ];
    body.glue_touching_with(&[], &given).expect("glued");
    assert_valid(&body, "ball in a ring");
    let caps = body
        .faces
        .values()
        .filter(|f| {
            let surface = f.surface.as_ref().map(|s| &s.geometry);
            matches!(surface, Some(SurfaceGeometry::Sphere { .. }))
        })
        .count();
    assert_eq!(caps, 2, "the ball's halves");
}

/// A touch a hair over the tolerance from a ball's pole, a hair inside it
/// off the seam, is the pole's. Recorded failing state: the seam was split
/// 7e-9 from its end (corpus BL-I 9940).
#[test]
fn a_touch_beside_a_seams_end_is_at_the_end() {
    let tol = Tolerance::default().linear_reach();
    let mut body = BRep::sphere(1.0).expect("ball");
    let pole = body
        .vertices
        .values()
        .map(|v| v.position)
        .max_by(|p, q| p.z.total_cmp(&q.z))
        .expect("a pole");
    // The seam leaves the pole in the plane y = 0.
    let along = body
        .edges
        .values()
        .filter_map(|e| e.curve.as_ref())
        .map(|c| c.geometry.point_at(0.5 * (c.t_start + c.t_end)).x.signum())
        .next()
        .expect("a seam");
    let step = crate::geometry::Vec3::new(along * 0.7 * tol, 0.8 * tol, 0.0);
    assert!(step.length() > tol);
    assert!(body.contact_place(pole + step, tol).distance_to(&pole) == 0.0);
    // Farther along the seam than the tolerance it is the seam's.
    let far = pole + step * 3.0;
    assert!(body.contact_place(far, tol).distance_to(&far) == 0.0);
    // Its mark splits nothing.
    let edges = body.edges.len();
    body.mark_contact_point(pole + step).expect("marked");
    assert_eq!(body.edges.len(), edges);
}

/// A place a micron from a thin wedge's edge is held by both its sides, two
/// nanometres apart there, and no touch: they meet in that edge. The two sides
/// of a slab under the resolution thick meet in none, and touch. Recorded failing
/// state: each side was given a vertex, and the wedge touched itself (corpus
/// CT-E 5860).
#[test]
fn neighbours_beside_their_edge_do_not_touch() {
    let at = crate::geometry::Point3::new;
    let up = crate::geometry::Vec3::new(0.0, 0.0, 1.0);
    let mut wedge = BRep::prism(
        &[at(0.0, 0.0, 0.0), at(1.0, 0.0, 0.0), at(1.0, 0.002, 0.0)],
        up,
        1.0,
    )
    .expect("a wedge");
    let beside = at(1e-6, 1e-9, 0.5);
    let tol = Tolerance::default().linear_reach();
    assert_eq!(wedge.holders_of(&beside, tol).len(), 2);
    assert_eq!(wedge.mark_contact_point(beside).expect("read"), 0);
    let thin = 0.5 * tol;
    let mut slab = BRep::prism(
        &[
            at(0.0, 0.0, 0.0),
            at(1.0, 0.0, 0.0),
            at(1.0, thin, 0.0),
            at(0.0, thin, 0.0),
        ],
        up,
        1.0,
    )
    .expect("a slab");
    assert_eq!(
        slab.mark_contact_point(at(0.5, 0.0, 0.5)).expect("marked"),
        2
    );
}
