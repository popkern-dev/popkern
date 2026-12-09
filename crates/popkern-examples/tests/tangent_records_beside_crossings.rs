//! Tangent-curve records beside crossing records (tangency design §4.8
//! W3c): a rod lying along a stepped block's lower top and running into
//! the step meets the block in a crossing circle on the step's wall and
//! a tangent line along the top. Material keeps its side across the
//! line, so it bounds no region: it goes to the contact reading, the
//! crossing builds. The union touches itself along the line: declined
//! with its contacts by default, one general body under `General`. The
//! common and the differences keep only one side of the line and touch
//! nowhere. Recorded failing state: with the line in the arrangement
//! (only all-tangent booleans routed their records as contact curves)
//! the union served one valid-reading solid touching itself along the
//! line under every policy.

use std::f64::consts::PI;

use popkern_bool::{
    BoolError, BoolOperation, BoolOptions, NonManifoldPolicy, boolean_with_options,
};
use popkern_core::geometry::{Point3, Transform3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind};

fn block(lo: (f64, f64, f64), hi: (f64, f64, f64), tol: Tolerance) -> BRep {
    let rect = |z: f64| {
        vec![
            Point3::new(lo.0, lo.1, z),
            Point3::new(hi.0, lo.1, z),
            Point3::new(hi.0, hi.1, z),
            Point3::new(lo.0, hi.1, z),
        ]
    };
    BRep::polygon_frustum(&rect(lo.2), &rect(hi.2), tol).expect("block")
}

fn options(non_manifold: NonManifoldPolicy) -> BoolOptions {
    BoolOptions { non_manifold }
}

/// The stepped block (volume 290) and the rod (radius 1, x from −4 to
/// 4, its lowest ruling on the top z = 0, its last 2 inside the step).
fn operands() -> (BRep, BRep) {
    let tol = Tolerance::default();
    let base = block((-5.0, -5.0, -2.0), (5.0, 5.0, 0.0), tol);
    let step = block((2.0, -5.0, -1.0), (5.0, 5.0, 3.0), tol);
    let stepped = boolean_with_options(
        BoolOperation::Union,
        base,
        step,
        tol,
        None,
        &BoolOptions::default(),
    )
    .expect("the stepped block");
    let rod = BRep::cylinder(1.0, 8.0, tol)
        .and_then(|r| r.transform(&Transform3::rotation_y(0.5 * PI)))
        .and_then(|r| r.transform(&Transform3::translation(-4.0, 0.0, 1.0)))
        .expect("the rod");
    (stepped, rod)
}

fn volume(body: &BRep) -> f64 {
    popkern_measure::body_volume(body, &body.tolerance).expect("volume")
}

/// The union under the declining policy: `Ok` when it declines with
/// contacts on the tangent line alone, else what it did.
fn union_declines_on_the_line(stepped: &BRep, rod: &BRep) -> Result<(), String> {
    let declined = boolean_with_options(
        BoolOperation::Union,
        stepped.clone(),
        rod.clone(),
        Tolerance::default(),
        None,
        &options(NonManifoldPolicy::Decline),
    );
    match declined {
        Err(BoolError::NonManifoldResult { contacts }) if !contacts.is_empty() => {
            match contacts.iter().map(|c| c.location).find(|p| {
                !(p.z.abs() < 1e-5 && p.y.abs() < 1e-5 && (-4.0 - 1e-5..=2.0 + 1e-5).contains(&p.x))
            }) {
                Some(p) => Err(format!("a contact off the tangent line: {p:?}")),
                None => Ok(()),
            }
        }
        other => Err(format!(
            "the union touching itself serves: {:?}",
            other.map(|b| b.faces.len())
        )),
    }
}

#[test]
fn the_union_touches_itself_along_the_tangent_line() {
    let (stepped, rod) = operands();
    let tol = Tolerance::default();
    if let Err(why) = union_declines_on_the_line(&stepped, &rod) {
        panic!("{why}");
    }
    let general = boolean_with_options(
        BoolOperation::Union,
        stepped,
        rod,
        tol,
        None,
        &options(NonManifoldPolicy::General),
    )
    .expect("the general union serves");
    assert_eq!(general.body_kind(), BodyKind::General);
    assert!(!general.contacts().is_empty(), "the line contact held");
    let errors = general.validate_all();
    assert!(errors.is_empty(), "{errors:?}");
    let want = 290.0 + 6.0 * PI;
    assert!((volume(&general) - want).abs() < 1e-6 * want);
}

/// The negative control (`Mechanism::TangentRecordsToContacts`): with
/// the tangent line left in the arrangement the union serves one solid
/// touching itself along it, the recorded failing state.
#[test]
fn the_line_left_in_the_arrangement_serves_the_touching_union() {
    use popkern_core::mechanism::{Mechanism, with_disabled};
    let (stepped, rod) = operands();
    let off = with_disabled(&[Mechanism::TangentRecordsToContacts], || {
        union_declines_on_the_line(&stepped, &rod)
    });
    assert!(off.is_err(), "the union declines without the mechanism");
}

/// The common and both differences keep one side of the line: valid
/// solids touching nowhere, of the volumes the crossing alone decides,
/// under every policy.
#[test]
fn one_side_kept_touches_nowhere() {
    let (stepped, rod) = operands();
    let tol = Tolerance::default();
    let cases = [
        (BoolOperation::Intersection, false, 2.0 * PI),
        (BoolOperation::Subtraction, false, 290.0 - 2.0 * PI),
        (BoolOperation::Subtraction, true, 6.0 * PI),
    ];
    for policy in [
        NonManifoldPolicy::Decline,
        NonManifoldPolicy::SplitToManifold,
        NonManifoldPolicy::General,
    ] {
        for (op, swap, want) in cases {
            let (x, y) = if swap {
                (rod.clone(), stepped.clone())
            } else {
                (stepped.clone(), rod.clone())
            };
            let body = boolean_with_options(op, x, y, tol, None, &options(policy))
                .unwrap_or_else(|e| panic!("{op:?} {swap} {policy:?}: {e}"));
            assert_eq!(
                body.body_kind(),
                BodyKind::Solid,
                "{op:?} {swap} {policy:?}"
            );
            assert!(body.contacts().is_empty(), "{op:?} {swap} {policy:?}");
            assert!(body.validate_all().is_empty(), "{op:?} {swap} {policy:?}");
            assert!(
                (volume(&body) - want).abs() < 1e-6 * want,
                "{op:?} {swap} {policy:?}: {} for {want}",
                volume(&body)
            );
        }
    }
}

/// The N-ary partition reads the pair's tangent line as the
/// two-operand boolean does (recorded failing state: its union served
/// touching itself along the line, the line kept in its arrangement).
#[test]
fn the_nary_union_reads_the_tangent_line_too() {
    use popkern_bool::{SetExpr, nary_boolean};
    let (stepped, rod) = operands();
    let tol = Tolerance::default();
    let union = SetExpr::body(0).or(SetExpr::body(1));
    match nary_boolean(
        &[&stepped, &rod],
        &union,
        tol,
        &options(NonManifoldPolicy::Decline),
    ) {
        Err(BoolError::NonManifoldResult { contacts }) => assert!(!contacts.is_empty()),
        other => panic!(
            "the union touching itself serves: {:?}",
            other.map(|b| b.faces.len())
        ),
    }
    let general = nary_boolean(
        &[&stepped, &rod],
        &union,
        tol,
        &options(NonManifoldPolicy::General),
    )
    .expect("the general union serves");
    assert_eq!(general.body_kind(), BodyKind::General);
    assert!(!general.contacts().is_empty(), "the line contact held");
    assert!(general.validate_all().is_empty());
    let want = 290.0 + 6.0 * PI;
    assert!((volume(&general) - want).abs() < 1e-6 * want);
    let common = nary_boolean(
        &[&stepped, &rod],
        &SetExpr::body(0).and(SetExpr::body(1)),
        tol,
        &options(NonManifoldPolicy::Decline),
    )
    .expect("the common serves");
    assert!((volume(&common) - 2.0 * PI).abs() < 1e-6 * 2.0 * PI);
}
