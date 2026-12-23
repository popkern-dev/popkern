//! Each boolean ladder's rungs (`tools/structural-tests/ladder_register.txt`):
//! a scene per rung and the climb it leaves in the log.
//!
//! A first rung that serves leaves no climb, and few scenes reach the
//! later ones by themselves, so each test forces the rungs before its own
//! to decline and checks that the rung named then serves a valid body of
//! the same volume.

use std::sync::{Mutex, MutexGuard, PoisonError};

use popkern_bool::ops::imprint::imprint;
use popkern_bool::perturbation::{PerturbationConfig, boolean_with_perturbation};
use popkern_bool::{
    BoolOperation, BoolOptions, NonManifoldPolicy, SheetBooleanResult, boolean, boolean_bodies,
    boolean_with_options, boolean_with_sheets,
};
use popkern_core::attempt::{AttemptLog, AttemptOutcome, with_forced_decline};
use popkern_core::decision::{self, DecisionLog};
use popkern_core::geometry::{
    CurveGeometry, CurveOnEdge, NurbsSurface, Point3, SurfaceGeometry, Transform3, Vec3,
};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

type Forced = &'static [(&'static str, &'static str)];

fn block(at: [f64; 3], size: [f64; 3]) -> BRep {
    let [x, y, z] = at;
    let base = [
        (0.0, 0.0),
        (size[0], 0.0),
        (size[0], size[1]),
        (0.0, size[1]),
    ]
    .map(|(dx, dy)| Point3::new(x + dx, y + dy, z));
    BRep::prism(&base, Vec3::new(0.0, 0.0, 1.0), size[2]).expect("block")
}

fn under(non_manifold: NonManifoldPolicy) -> BoolOptions {
    BoolOptions { non_manifold }
}

fn volume(body: &BRep) -> f64 {
    let faces: Vec<_> = body.faces.keys().collect();
    body.enclosed_folded_volume(&faces).expect("closed").abs()
}

/// Held by each test: a forced decline reaches every thread, the other
/// tests' unforced booleans too.
fn alone() -> MutexGuard<'static, ()> {
    static ONE: Mutex<()> = Mutex::new(());
    ONE.lock().unwrap_or_else(PoisonError::into_inner)
}

/// `run` with `forced` declining, and what it decided.
fn forced<T>(forced: Forced, run: impl FnOnce() -> T) -> (T, DecisionLog) {
    decision::record(|| with_forced_decline(forced, run))
}

/// Assert that every climb of `ladder` ended on `rung`, and there is one.
fn served_by(log: &DecisionLog, ladder: &str, rung: &str) {
    let served: Vec<_> = log
        .climbs_of(ladder)
        .filter_map(AttemptLog::served)
        .collect();
    assert!(!served.is_empty(), "{ladder}: {:#?}", log.rendered());
    assert!(served.iter().all(|s| *s == rung), "{ladder}: {served:?}");
}

/// Two blocks crossing at a corner.
fn crossing() -> (BRep, BRep) {
    (block([0.0; 3], [1.0; 3]), block([0.5, 0.5, 0.5], [1.0; 3]))
}

/// A plate of eight holes and a cutter over its bare corner: the holes
/// lie far from the cut.
fn drilled_plate() -> (BRep, BRep) {
    let mut plate = block([0.0; 3], [10.0, 6.0, 1.0]);
    for i in 0..8 {
        let hole = BRep::cylinder(0.3, 3.0)
            .and_then(|c| {
                let (x, y) = (1.0 + f64::from(i % 4) * 1.5, 1.0 + f64::from(i / 4) * 3.0);
                c.transform(&Transform3::translation(x, y, -1.0))
            })
            .expect("hole");
        plate = boolean(BoolOperation::Subtraction, plate, hole, None).expect("drilled");
    }
    (plate, block([8.0, 2.0, 0.5], [1.0; 3]))
}

fn cut(a: &BRep, b: &BRep) -> BRep {
    boolean(BoolOperation::Subtraction, a.clone(), b.clone(), None).expect("cut")
}

/// `forced` declining, the cut of `a` by `b` keeps its shape and
/// `ladder` ends on `rung`.
fn cut_is_served_by(a: &BRep, b: &BRep, declining: Forced, ladder: &str, rung: &str) {
    let plain = cut(a, b);
    let (body, log) = forced(declining, || cut(a, b));
    served_by(&log, ladder, rung);
    assert!(body.validate_all().is_empty(), "{rung}");
    assert!((volume(&body) - volume(&plain)).abs() < 1e-9, "{rung}");
}

#[test]
fn each_extent_serves_the_same_cut() {
    let _alone = alone();
    let (plate, cutter) = drilled_plate();
    const HOLES: (&str, &str) = ("boolean extent", "near faces, far holes carried");
    cut_is_served_by(&plate, &cutter, &[HOLES], HOLES.0, "near faces");
    cut_is_served_by(
        &plate,
        &cutter,
        &[HOLES, ("boolean extent", "near faces")],
        HOLES.0,
        "whole bodies",
    );
}

#[test]
fn each_selection_serves() {
    let _alone = alone();
    let (a, b) = crossing();
    const COMPLEX: (&str, &str) = ("boolean selection", "cell complex");
    const SPLIT: (&str, &str) = ("boolean selection", "cell complex, split into bodies");
    cut_is_served_by(&a, &b, &[COMPLEX, SPLIT], COMPLEX.0, "cellular classifier");

    // Cubes sharing an edge: two bodies under the split policy.
    let (a, b) = (
        block([0.0; 3], [2.0; 3]),
        block([1.0, 1.0, -1.0], [2.0, 2.0, 4.0]),
    );
    let notch = block([0.0, 0.0, -1.0], [1.0, 1.0, 4.0]);
    let options = under(NonManifoldPolicy::SplitToManifold);
    let once = cut(&a, &notch);
    let split =
        |body: BRep| boolean_bodies(BoolOperation::Subtraction, body, b.clone(), None, &options);
    // Its first rung skipped, a split that serves leaves no climb: the
    // split forced to decline shows it was the one asked.
    let (bodies, log) = forced(&[], || split(once.clone()).expect("two bodies"));
    assert_eq!(bodies.len(), 2);
    assert_eq!(log.climbs_of(COMPLEX.0).count(), 0);
    let (_, log) = forced(&[SPLIT], || split(once));
    let climb = log.climbs_of(COMPLEX.0).last().expect("a climb");
    assert!(
        climb
            .attempts
            .iter()
            .any(|a| a.rung == SPLIT.1 && matches!(a.outcome, AttemptOutcome::Declined(_)))
    );
}

#[test]
fn graph_identity_serves_where_the_vertex_table_declines() {
    let _alone = alone();
    let (a, b) = crossing();
    cut_is_served_by(
        &a,
        &b,
        &[("vertex identity", "vertex table")],
        "vertex identity",
        "graph identity",
    );
}

#[test]
fn each_face_walk_serves() {
    let _alone = alone();
    let (a, b) = crossing();
    cut_is_served_by(
        &a,
        &b,
        &[("face walk", "chart walk")],
        "face walk",
        "3D-Newell walk",
    );
    let (plate, cutter) = drilled_plate();
    // A cut that carries the far holes has none left to peel.
    const CARRIED: (&str, &str) = ("boolean extent", "near faces, far holes carried");
    const PEELED: (&str, &str) = ("face walk extent", "far holes peeled");
    cut_is_served_by(&plate, &cutter, &[CARRIED, PEELED], PEELED.0, "whole face");
}

/// A comb across a block: the block's top falls into strips whose
/// verdicts follow from one.
#[test]
fn one_ray_per_fragment_serves_where_parity_declines() {
    let _alone = alone();
    let mut comb = block([-1.0, -3.0, 0.5], [9.0, 1.0, 1.0]);
    for i in 0..4 {
        let tooth = block([f64::from(i) * 2.0, -2.5, 0.5], [1.0, 9.0, 1.0]);
        comb = boolean(BoolOperation::Union, comb, tooth, None).expect("comb");
    }
    let slab = block([-1.0, 0.0, 0.0], [9.0, 4.0, 1.0]);
    const CELLULAR: [(&str, &str); 2] = [
        ("boolean selection", "cell complex"),
        ("boolean selection", "cell complex, split into bodies"),
    ];
    const NO_PARITY: Forced = &[
        CELLULAR[0],
        CELLULAR[1],
        ("fragment verdict", "seed and flip parity"),
    ];
    cut_is_served_by(
        &slab,
        &comb,
        NO_PARITY,
        "fragment verdict",
        "one ray per fragment",
    );
}

/// Two cubes meeting along an edge: the split policy serves them side by
/// side when the pipeline declines.
#[test]
fn touching_operands_are_served_side_by_side() {
    let _alone = alone();
    let (a, b) = (block([0.0; 3], [1.0; 3]), block([1.0, 1.0, 0.0], [1.0; 3]));
    let options = under(NonManifoldPolicy::SplitToManifold);
    let (bodies, log) = forced(&[("boolean route", "boolean pipeline")], || {
        boolean_bodies(BoolOperation::Union, a, b, None, &options).expect("two bodies")
    });
    assert_eq!(bodies.len(), 2);
    served_by(&log, "boolean route", "touching operands side by side");
}

/// A crossing pair of one sense answers with the pair as given; the
/// reversed pair is `operation_sense_tests`'.
#[test]
fn a_pair_of_one_sense_has_no_reversed_rung() {
    let _alone = alone();
    let (a, b) = crossing();
    let (declined, log) = forced(&[("operand senses", "as given")], || {
        boolean(BoolOperation::Union, a, b, None)
    });
    assert!(declined.is_err());
    let climb = log.climbs_of("operand senses").next().expect("a climb");
    assert_eq!(climb.served(), None);
}

#[test]
fn a_search_finds_the_touches_the_glue_was_not_given() {
    let _alone = alone();
    let ball = BRep::sphere(0.5)
        .and_then(|s| s.transform(&Transform3::translation(0.5, 0.5, 1.5)))
        .expect("ball");
    let (a, b) = (block([0.0; 3], [1.0; 3]), ball);
    let options = under(NonManifoldPolicy::General);
    let (body, log) = forced(&[("general glue", "glue at the found touches")], || {
        boolean_with_options(BoolOperation::Union, a, b, None, &options).expect("one body")
    });
    served_by(&log, "general glue", "glue where a search finds touches");
    assert!(body.validate_all().is_empty());
}

#[test]
fn a_perturbed_retry_serves_where_the_boolean_declines() {
    let _alone = alone();
    let (a, b) = crossing();
    let (body, log) = forced(&[("perturbation", "unperturbed boolean")], || {
        boolean_with_perturbation(BoolOperation::Union, &a, &b, &PerturbationConfig::default())
    });
    served_by(&log, "perturbation", "perturbed retry");
    assert!((volume(&body.expect("served")) - 1.875).abs() < 1e-6);
}

#[test]
fn an_imprint_splits_along_the_curves_where_the_partition_declines() {
    let _alone = alone();
    let (a, b) = crossing();
    let plain = imprint(&a, &b).expect("imprint").imprinted_target;
    let (body, log) = forced(&[("imprint", "partition imprint")], || {
        imprint(&a, &b).expect("imprint").imprinted_target
    });
    served_by(&log, "imprint", "split along the intersection curves");
    assert_eq!(body.faces.len(), plain.faces.len());
}

const NO_COMPLEX: Forced = &[("sheet boolean", "cell complex")];

/// A block cut by `sheet` with the complex declining: its pieces.
fn halved(sheet: &BRep, declining: Forced) -> (Vec<BRep>, DecisionLog) {
    let block = block([0.0; 3], [1.0; 3]);
    let (result, log) = forced(declining, || {
        boolean_with_sheets(
            BoolOperation::Subtraction,
            &block,
            sheet,
            Tolerance::default(),
        )
    });
    match result.expect("cut") {
        SheetBooleanResult::Pieces(pieces) => (pieces, log),
        SheetBooleanResult::Solid(body) => (vec![body], log),
        _ => panic!("a cut makes solids"),
    }
}

/// A quad across the block, one corner `bow` off its plane: then a
/// bilinear patch between straight edges.
fn quad(bow: f64) -> BRep {
    let mut quad = BRep::sheet_quad(-1.0, 2.0, -1.0, 2.0, 0.5).expect("quad");
    if bow == 0.0 {
        return quad;
    }
    // The constructor's quad has a face on each side: one is taken off.
    let back = quad.faces.keys().last().expect("a back face");
    quad.retire_faces_to_boundary(&[back]).expect("one face");
    quad.settle_open_shells();
    let face = quad.faces.keys().next().expect("a face");
    let corner = quad.vertices.keys().next().expect("a corner");
    let at = quad.vertices[corner].position;
    quad.set_vertex_position(corner, Point3::new(at.x, at.y, at.z + bow));
    let edges: Vec<_> = quad.edges.iter().map(|(e, d)| (e, d.half_edge)).collect();
    for (edge, he) in edges {
        let from = quad.vertices[quad.half_edges[he].origin].position;
        let to = quad.vertices[quad.half_edges[quad.half_edges[he].next].origin].position;
        quad.set_edge_curve(
            edge,
            Some(CurveOnEdge {
                geometry: CurveGeometry::Line {
                    origin: from,
                    direction: to - from,
                },
                t_start: 0.0,
                t_end: 1.0,
            }),
        );
    }
    let [a, b, c, d]: [Point3; 4] = quad
        .face_outer_loop_positions(face)
        .try_into()
        .expect("four corners");
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    quad.edit_face_surface(face, |surface| {
        if let Some(surface) = surface {
            surface.geometry = SurfaceGeometry::Nurbs(NurbsSurface {
                degree_u: 1,
                degree_v: 1,
                knots_u: knots.clone(),
                knots_v: knots,
                control_points: vec![a, d, b, c],
                num_u: 2,
                num_v: 2,
                weights: vec![1.0; 4],
            });
        }
    });
    quad.recompute_face_pcurves(face).expect("pcurves");
    quad
}

#[test]
fn each_way_of_cutting_by_a_sheet_serves() {
    let _alone = alone();
    const LADDER: &str = "sheet boolean";
    let (pieces, log) = halved(&quad(0.0), NO_COMPLEX);
    assert_eq!(pieces.len(), 2);
    served_by(&log, LADDER, "split along the sheet's plane");

    // Nearly flat, and served flat: said, with how far off it lay.
    let bow = 100.0 * Tolerance::default().linear();
    let (pieces, log) = halved(&quad(bow), NO_COMPLEX);
    served_by(
        &log,
        LADDER,
        "split along the plane nearest a nearly flat sheet",
    );
    assert_eq!(pieces.len(), 2, "{:#?}", log.rendered());
    assert_eq!(log.by_site("SheetFlattened").count(), 1);
}

/// A solid keeps its side of a sheet by the sheet's curves imprinted on
/// it where the complex declines.
#[test]
fn a_sheet_is_imprinted_and_trimmed() {
    let _alone = alone();
    let block = block([0.0; 3], [1.0; 3]);
    let (result, log) = forced(NO_COMPLEX, || {
        boolean_with_sheets(
            BoolOperation::Intersection,
            &quad(0.0),
            &block,
            Tolerance::default(),
        )
    });
    assert!(matches!(
        result.expect("trimmed"),
        SheetBooleanResult::OpenShell(_)
    ));
    served_by(&log, "sheet boolean", "imprint and trim");
}
