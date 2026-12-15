//! Pairs of faces found apart are not marched again (PK-1405): a G2
//! rounded box (114 faces, its corner patches touching at vertices)
//! validated twice answers every pair from the memo, with the same
//! findings, and a body a boolean made from it answers the pairs of the
//! faces it carried unchanged.

#[path = "generated_corpus/mod.rs"]
mod generated_corpus;

use generated_corpus::operand::{Kind, operand};
use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::transform::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::validation::{clear_self_intersection_memo, self_intersection_memo_stats};

/// `(hits, stored)` added by validating `body`, and its findings.
fn validate(body: &BRep) -> ((u64, u64), Vec<String>) {
    let before = self_intersection_memo_stats();
    let findings = body.validate_all().iter().map(|e| e.to_string()).collect();
    let after = self_intersection_memo_stats();
    ((after.0 - before.0, after.1 - before.1), findings)
}

#[test]
fn a_rounded_box_validated_again_marches_no_pair() {
    let g = operand(Kind::G, 0).brep.clone();
    clear_self_intersection_memo();
    let ((hits, stored), first) = validate(&g);
    assert_eq!(hits, 0, "a cleared memo answers nothing");
    assert!(stored > 50, "the box's corner pairs were marched: {stored}");
    let ((hits, again), second) = validate(&g);
    assert_eq!(
        (hits, again),
        (stored, 0),
        "every pair answered, none marched"
    );
    assert_eq!(first, second, "the same findings");
    assert!(first.is_empty(), "{first:?}");
}

#[test]
fn faces_a_boolean_carries_are_not_marched_again() {
    let g = operand(Kind::G, 0).brep.clone();
    clear_self_intersection_memo();
    let ((_, stored), _) = validate(&g);
    // A small block cut from one corner region of the box's flat top.
    let lo = g.vertices.values().fold([f64::MAX; 3], |a, v| {
        [
            a[0].min(v.position.x),
            a[1].min(v.position.y),
            a[2].min(v.position.z),
        ]
    });
    let hi = g.vertices.values().fold([f64::MIN; 3], |a, v| {
        [
            a[0].max(v.position.x),
            a[1].max(v.position.y),
            a[2].max(v.position.z),
        ]
    });
    let s = 0.2;
    let cutter = BRep::unit_cube(Tolerance::default())
        .expect("cube")
        .transform(&Transform3::translation(-0.5, -0.5, -0.5))
        .expect("centred")
        .transform(&Transform3::scale_uniform(s))
        .expect("scaled")
        .transform(&Transform3::translation(
            0.5 * (lo[0] + hi[0]),
            0.5 * (lo[1] + hi[1]),
            hi[2],
        ))
        .expect("placed");
    let cut = boolean(
        BoolOperation::Subtraction,
        g.clone(),
        cutter,
        Tolerance::default(),
        None,
    )
    .expect("cut");
    assert!(cut.faces.len() > g.faces.len(), "the cut adds faces");
    let ((hits, _), findings) = validate(&cut);
    assert!(findings.is_empty(), "{findings:?}");
    assert!(
        hits * 10 >= stored * 8,
        "most of the box's pairs are carried and answered: {hits} of {stored}"
    );
}
