//! Cellular decline honesty (PK-351).
//!
//! The cellular selection is the boolean pipeline's route (graph-merge,
//! once its fallback, retired at plan Stage 7d). These pins hold two
//! facts:
//!
//! 1. On a representative operand corpus the cellular route serves
//!    every operation — the decline registry stays EMPTY. If this
//!    ever fails, the recorded reasons say exactly which operation
//!    declined and why (the reason used to be discarded with
//!    `.ok()`, unlogged on all builds).
//! 2. The recording mechanism itself works: a recorded degeneracy
//!    logs its cellular decline before the boolean declines.
//!
//! Process-global registry: safe under nextest (process per test).

use popkern_bool::merge_fallback::MergeFallbackReason;
use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn shifted_cube(dx: f64, dy: f64, dz: f64, scale: f64) -> BRep {
    BRep::unit_cube(tol())
        .expect("cube builds")
        .transform(&Transform3::scale_uniform(scale))
        .expect("scales")
        .transform(&Transform3::translation(dx, dy, dz))
        .expect("translates")
}

#[test]
fn cellular_serves_the_corpus_without_fallback() {
    let decisions = popkern_core::decision::Recording::start();
    let cube = shifted_cube(0.0, 0.0, 0.0, 1.0);
    let offset_cube = shifted_cube(0.5, 0.5, 0.5, 1.0);
    let cylinder = BRep::cylinder(0.4, 2.0, tol()).expect("cylinder builds");
    // Sphere at the cube's CENTER — the generic curved-surface case.
    // (A sphere centered exactly ON a cube vertex is the recorded
    // degeneracy pinned separately below.)
    let sphere = BRep::sphere(0.7, tol())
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
        let result = boolean(op, a.clone(), b.clone(), tol(), None)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        assert!(result.validate().is_ok(), "{label}: result must validate");
    }

    let events = popkern_bool::decision::BoolDecision::merge_fallbacks(&decisions.log());
    assert!(
        events.is_empty(),
        "cellular selection must serve the corpus; fallbacks fired: {events:?}"
    );
}

/// A sphere centered exactly ON a cube vertex: the intersection curve
/// runs through the corner vertex itself. Cellular assembly leaves a
/// shell gap (recorded as the decline reason), the complex finds a
/// membership conflict, and the boolean declines transactionally
/// rather than serving a body with missing regions. This pin holds BOTH honesty contracts:
/// the fallback is recorded, and the decline is a typed error — never
/// a silent route change or a silently-wrong body.
#[test]
fn corner_centered_sphere_union_records_fallback_and_declines() {
    let decisions = popkern_core::decision::Recording::start();
    let cube = shifted_cube(0.0, 0.0, 0.0, 1.0);
    let sphere = BRep::sphere(0.7, tol()).expect("sphere builds");
    let result = boolean(BoolOperation::Union, cube, sphere, tol(), None);
    let events = popkern_bool::decision::BoolDecision::merge_fallbacks(&decisions.log());
    match result {
        Err(_) => {
            assert!(
                events
                    .iter()
                    .any(|e| matches!(e.reason, MergeFallbackReason::CellularInvalid(_))),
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
