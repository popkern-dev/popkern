use super::super::pairwise::all;
use super::*;
use popkern_core::attempt::with_forced_decline;
use popkern_core::decision;
use popkern_core::geometry::{Point3, Transform3, Vec3};

/// The partition declining, for a test of what stands in for it.
const NO_PARTITION: &[(&str, &str)] = &[("N-body boolean", "partition")];

fn cube_at(x: f64, y: f64, z: f64) -> BRep {
    BRep::unit_cube()
        .expect("cube")
        .transform(&Transform3::translation(x, y, z))
        .expect("moved")
}

fn volume(body: &BRep) -> f64 {
    let faces: Vec<_> = body.faces.keys().collect();
    body.enclosed_folded_volume(&faces).expect("closed").abs()
}

/// A declined partition falls back to two-operand booleans over the
/// expression, one climb recording it.
#[test]
fn a_declined_partition_falls_back_to_pairwise_booleans() {
    let (a, b, c) = (
        cube_at(0.0, 0.0, 0.0),
        cube_at(0.5, 0.0, 0.0),
        cube_at(0.25, 0.5, 0.0),
    );
    let bodies = [&a, &b, &c];
    let options = BoolOptions::default();
    let a_not_c = SetExpr::Minus(Box::new(SetExpr::Body(0)), Box::new(SetExpr::Body(2)));
    for expr in [SetExpr::Any, SetExpr::All, a_not_c] {
        let served = nary_boolean(&bodies, &expr, &options).expect("partition");
        let (fell_back, log) = decision::record(|| {
            with_forced_decline(NO_PARTITION, || nary_boolean(&bodies, &expr, &options))
        });
        let fell_back = fell_back.expect("fallback");
        assert!(fell_back.validate_all().is_empty(), "{expr:?}");
        assert_eq!(fell_back.faces.len(), served.faces.len(), "{expr:?}");
        assert!(
            (volume(&fell_back) - volume(&served)).abs() < 1e-9,
            "{expr:?}"
        );
        let climb = log.climbs_of("N-body boolean").next().expect("a climb");
        assert_eq!(climb.served(), Some("pairwise booleans"));
    }
}

/// A declined partition whose fold answers (a non-manifold result: two
/// cubes touching along an edge) serves the fold's answer, not the
/// partition's decline (PK-1183).
#[test]
fn a_declined_partition_answers_as_its_fold_does() {
    let (a, b) = (cube_at(0.0, 0.0, 0.0), cube_at(1.0, 1.0, 0.0));
    let answer = with_forced_decline(NO_PARTITION, || {
        nary_boolean(&[&a, &b], &SetExpr::Any, &BoolOptions::default())
    });
    assert!(
        matches!(answer, Err(BoolError::NonManifoldResult { .. })),
        "{answer:?}"
    );
    assert!(is_answer(&BoolError::Cancelled));
}

/// One evaluation of a counting expression is its whole expansion, past
/// the limit on a fold's booleans, and is never refused.
#[test]
fn a_counting_expression_is_expanded_within_its_budget() {
    let (a, b, c) = (
        cube_at(0.0, 0.0, 0.0),
        cube_at(0.5, 0.0, 0.0),
        cube_at(0.25, 0.0, 0.0),
    );
    let bodies = [&a, &b, &c];
    let options = BoolOptions::default();
    let shared = SetExpr::AtLeast(2);
    let served = nary_boolean(&bodies, &shared, &options).expect("partition");
    let fell_back = with_forced_decline(NO_PARTITION, || nary_boolean(&bodies, &shared, &options))
        .expect("fallback");
    assert!((volume(&fell_back) - volume(&served)).abs() < 1e-9);

    let work = Work {
        bodies: &bodies,
        held: &[],
        tolerance: Tolerance::default(),
        options: &options,
    };
    let mut budget = work.budget();
    fold(&work, &shared, &mut budget)
        .expect("few enough bodies")
        .expect("expanded");
    assert!(budget.spent() > PAIRWISE_LIMIT, "{}", budget.spent());
}

/// The fallback over a predicate stops at its budget with a typed error,
/// which no other rung answers for.
#[test]
fn a_spent_budget_is_a_typed_answer() {
    let bodies = [
        cube_at(0.0, 0.0, 0.0),
        cube_at(0.5, 0.0, 0.0),
        cube_at(0.0, 0.5, 0.0),
    ];
    let bodies: Vec<&BRep> = bodies.iter().collect();
    let options = BoolOptions::default();
    let work = Work {
        bodies: &bodies,
        held: &[],
        tolerance: Tolerance::default(),
        options: &options,
    };
    assert!(all(&work, crate::BoolOperation::Union, &mut Budget::new(2)).is_ok());
    let spent = all(&work, crate::BoolOperation::Union, &mut Budget::new(1))
        .expect_err("two booleans need two");
    assert!(
        matches!(spent, BoolError::AttemptsExhausted(_)),
        "{spent:?}"
    );
    assert!(is_answer(&spent));
}

/// Pieces that touch only until a later step covers where they meet are no
/// answer: two of three overlapping cubes at least, taken pair by pair, and
/// two cubes along an edge with a third over it. Each step's contact was
/// taken as the result's own.
#[test]
fn a_steps_contact_the_finished_body_has_not_is_no_answer() {
    let twice = [
        cube_at(0.0, 0.0, 0.0),
        cube_at(0.5, 0.0, 0.0),
        cube_at(0.25, 0.5, 0.25),
    ];
    let covered = [
        cube_at(0.0, 0.0, 0.0),
        cube_at(1.0, 1.0, 0.0),
        BRep::prism(
            &[(0.5, 0.5), (1.5, 0.5), (1.5, 1.5), (0.5, 1.5)].map(|(x, y)| Point3::new(x, y, -1.0)),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
        )
        .expect("the cover"),
    ];
    let options = BoolOptions::default();
    for (bodies, expr) in [(&twice, SetExpr::AtLeast(2)), (&covered, SetExpr::Any)] {
        let bodies: Vec<&BRep> = bodies.iter().collect();
        let served = nary_boolean(&bodies, &expr, &options).expect("partition");
        let fell_back =
            with_forced_decline(NO_PARTITION, || nary_boolean(&bodies, &expr, &options))
                .expect("pairwise");
        assert!(fell_back.validate_all().is_empty(), "{expr:?}");
        assert!(
            (volume(&fell_back) - volume(&served)).abs() < 1e-9,
            "{expr:?}"
        );
    }
}
