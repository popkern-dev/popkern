//! Selection honesty (PK-351): what decided a boolean's fragments is
//! never silent. These pins hold two facts:
//!
//! 1. On a representative operand corpus the cell complex decides every
//!    operation at the first try: no selection climb is recorded. If
//!    this ever fails, the climb says which rung declined and why.
//! 2. The record itself works: a degeneracy no rung serves records each
//!    one's decline before the boolean declines.

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;

fn shifted_cube(dx: f64, dy: f64, dz: f64, scale: f64) -> BRep {
    BRep::unit_cube()
        .expect("cube builds")
        .transform(&Transform3::scale_uniform(scale))
        .expect("scales")
        .transform(&Transform3::translation(dx, dy, dz))
        .expect("translates")
}

#[test]
fn the_complex_decides_the_corpus_at_the_first_try() {
    let decisions = popkern_core::decision::Recording::start();
    let cube = shifted_cube(0.0, 0.0, 0.0, 1.0);
    let offset_cube = shifted_cube(0.5, 0.5, 0.5, 1.0);
    let cylinder = BRep::cylinder(0.4, 2.0).expect("cylinder builds");
    // Sphere at the cube's CENTER — the generic curved-surface case.
    // (A sphere centered exactly ON a cube vertex is the recorded
    // degeneracy pinned separately below.)
    let sphere = BRep::sphere(0.7)
        .expect("sphere builds")
        .transform(&Transform3::translation(0.5, 0.5, 0.5))
        .expect("translates");

    let cases: Vec<(&str, BoolOperation, &BRep, &BRep)> = vec![
        ("cube-union", BoolOperation::Union, &cube, &offset_cube),
        (
            "cube-subtract",
            BoolOperation::Subtraction,
            &cube,
            &offset_cube,
        ),
        (
            "cube-intersect",
            BoolOperation::Intersection,
            &cube,
            &offset_cube,
        ),
        (
            "cube-cylinder",
            BoolOperation::Subtraction,
            &cube,
            &cylinder,
        ),
        ("cube-sphere", BoolOperation::Union, &cube, &sphere),
    ];
    for (label, op, a, b) in cases {
        let result =
            boolean(op, a.clone(), b.clone(), None).unwrap_or_else(|e| panic!("{label}: {e}"));
        assert!(result.validate().is_ok(), "{label}: result must validate");
    }

    let events = popkern_bool::decision::BoolDecision::selection_climbs(&decisions.log());
    assert!(
        events.is_empty(),
        "the complex must decide the corpus: {events:?}"
    );
}

/// A sphere centered exactly ON a cube vertex: the intersection curve
/// runs through the corner vertex itself. Cellular assembly leaves a
/// shell gap (recorded as the decline reason), the complex finds a
/// membership conflict, and the boolean declines transactionally
/// rather than serving a body with missing regions. Both declines are
/// recorded, and the boolean's is a typed error: never a silent route
/// change or a silently wrong body.
#[test]
fn corner_centered_sphere_union_records_fallback_and_declines() {
    let decisions = popkern_core::decision::Recording::start();
    let cube = shifted_cube(0.0, 0.0, 0.0, 1.0);
    let sphere = BRep::sphere(0.7).expect("sphere builds");
    let result = boolean(BoolOperation::Union, cube, sphere, None);
    let events = popkern_bool::decision::BoolDecision::selection_climbs(&decisions.log());
    match result {
        Err(_) => {
            assert!(
                events
                    .iter()
                    .any(|e| e.reasons().contains("assembled result invalid")),
                "the cellular decline must be recorded before the boolean declines: {events:?}"
            );
        }
        // If a future campaign makes this configuration serve, it must
        // do so through the primary route with the registry silent.
        Ok(body) => {
            assert!(body.validate().is_ok(), "served body must validate");
            assert!(
                events.is_empty(),
                "a served result must not hide fallback events: {events:?}"
            );
        }
    }
}
