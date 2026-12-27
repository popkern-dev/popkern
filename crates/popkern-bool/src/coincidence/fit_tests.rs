//! The looser fit: what it joins, what it refuses, and what it leaves alone.

use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::topology::{BRep, FaceHandle};

use crate::error::{RemediationAction, RemediationContext};
use crate::{
    BoolError, BoolOperation, BoolOptions, Fit, SetExpr, boolean_with_diagnostics,
    boolean_with_options, gap_to_close, nary_boolean,
};

/// The block from `lo` to `hi`, in metres.
fn block(lo: [f64; 3], hi: [f64; 3]) -> BRep {
    let p = |x: f64, y: f64| Point3::new(x, y, lo[2]);
    let profile = [
        p(lo[0], lo[1]),
        p(hi[0], lo[1]),
        p(hi[0], hi[1]),
        p(lo[0], hi[1]),
    ];
    BRep::prism(&profile, Vec3::Z, hi[2] - lo[2]).expect("block")
}

/// A 10 mm block and a 6 mm one standing `gap` metres off its side.
fn blocks(gap: f64) -> (BRep, BRep) {
    let x = 0.01 + gap;
    (
        block([0.0; 3], [0.01; 3]),
        block([x, 0.002, 0.002], [x + 0.006, 0.008, 0.008]),
    )
}

fn within(fit: f64) -> BoolOptions {
    BoolOptions {
        fit: Fit::Within(fit),
        ..BoolOptions::default()
    }
}

/// The widest tolerance an edge of `body` carries.
fn widest(body: &BRep) -> f64 {
    body.edges
        .values()
        .filter_map(|e| e.tolerance)
        .fold(0.0, f64::max)
}

/// The widest tolerance of the edges starting past `x`.
fn widest_of(body: &BRep, x: f64) -> f64 {
    body.edges
        .iter()
        .filter(|(e, _)| {
            body.edge_vertices(*e)
                .is_some_and(|(v, _)| body.vertices[v].position.x > x)
        })
        .filter_map(|(_, e)| e.tolerance)
        .fold(0.0, f64::max)
}

#[test]
fn blocks_a_gap_apart_unite_only_with_a_looser_fit() {
    let gap = 5e-6;
    let (a, b) = blocks(gap);
    let union = BoolOperation::Union;
    let apart = boolean_with_options(union, a.clone(), b.clone(), &BoolOptions::default())
        .expect("two lumps");
    assert_eq!(apart.faces.len(), 12, "the default leaves the gap");
    assert_eq!(widest(&apart), 0.0);

    let one = boolean_with_options(union, a.clone(), b.clone(), &within(2.0 * gap)).expect("one");
    assert!(one.validate_all().is_empty(), "{:?}", one.validate_all());
    assert_eq!(one.faces.len(), 11);
    assert_eq!(
        widest_of(&one, 0.012),
        0.0,
        "the far edges are as they were"
    );
    assert!(
        (widest(&one) - gap).abs() < 0.1 * gap,
        "the joined edges carry the gap: {:e}",
        widest(&one)
    );

    let (_, report) = boolean_with_diagnostics(union, &a, &b, Fit::Within(2.0 * gap)).expect("one");
    assert_eq!(report.fitted.len(), 1);
    assert!((report.fitted[0].gap - gap).abs() < 1e-9);
}

#[test]
fn a_gap_wider_than_the_fit_stays() {
    let (a, b) = blocks(5e-6);
    let two = boolean_with_options(BoolOperation::Union, a, b, &within(2e-6)).expect("two lumps");
    assert_eq!(two.faces.len(), 12);
    assert_eq!(widest(&two), 0.0);
}

#[test]
fn many_bodies_are_brought_together_in_turn() {
    let (a, b) = blocks(5e-6);
    let c = block([0.002, 0.01 + 4e-6, 0.002], [0.008, 0.016, 0.008]);
    let bodies = [&a, &b, &c];
    let one = nary_boolean(&bodies, &SetExpr::Any, &within(1e-5)).expect("one");
    assert!(one.validate_all().is_empty(), "{:?}", one.validate_all());
    assert_eq!(one.faces.len(), 16);
    let apart = nary_boolean(&bodies, &SetExpr::Any, &BoolOptions::default()).expect("three");
    assert_eq!(apart.faces.len(), 18);
}

#[test]
fn a_fit_that_would_swallow_a_wall_is_refused() {
    let (a, _) = blocks(0.0);
    let sheet = block([0.01 + 5e-6, 0.0, 0.0], [0.01 + 2.5e-5, 0.01, 0.01]);
    let refused = boolean_with_options(BoolOperation::Union, a, sheet, &within(1e-5));
    match refused {
        Err(BoolError::FitTooLarge { fit, limit, .. }) => {
            assert_eq!(fit, 1e-5);
            assert!((limit - 5e-6).abs() < 1e-8, "a quarter of 20 um: {limit:e}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_fit_is_a_distance() {
    for fit in [-1e-6, f64::NAN, f64::INFINITY] {
        let (a, b) = blocks(5e-6);
        let refused = boolean_with_options(BoolOperation::Union, a, b, &within(fit));
        assert!(
            matches!(refused, Err(BoolError::DegenerateInput(_))),
            "{refused:?}"
        );
    }
}

/// A decline names the gap where faces nearly touch, and only then.
#[test]
fn faces_nearly_together_are_named() {
    let declined = BoolError::ClassificationFailed {
        face: FaceHandle::default(),
        reason: "for the test".into(),
    };
    let (a, b) = blocks(5e-7);
    let near = gap_to_close(&declined, &[&a, &b]).expect("half a micron apart");
    assert!((near.gap - 5e-7).abs() < 1e-9, "{near:?}");
    let hint = declined.remediation_hint_with_context(&RemediationContext {
        gap: Some(near.gap),
        ..RemediationContext::default()
    });
    assert_eq!(hint.action, RemediationAction::LooserFit);
    assert!(hint.value.is_some_and(|fit| fit > near.gap));
    assert!(gap_to_close(&BoolError::Cancelled, &[&a, &b]).is_none());
    let (a, b) = blocks(5e-6);
    assert!(gap_to_close(&declined, &[&a, &b]).is_none(), "too far");
}

/// A rod of radius `r` standing on `foot`, `h` along `way`.
fn rod(r: f64, foot: [f64; 3], way: Vec3, h: f64) -> BRep {
    let [x, y, z] = foot;
    let turn = if way.x > 0.5 {
        Transform3::rotation_y(std::f64::consts::FRAC_PI_2)
    } else {
        Transform3::translation(0.0, 0.0, 0.0)
    };
    BRep::cylinder(r, h)
        .and_then(|c| c.transform(&turn))
        .and_then(|c| c.transform(&Transform3::translation(x, y, z)))
        .expect("rod")
}

/// A 10 mm block with a 6 mm hole through it.
fn holed() -> BRep {
    let tool = rod(0.003, [0.005, 0.005, -0.001], Vec3::Z, 0.012);
    let cut = BoolOperation::Subtraction;
    boolean_with_options(
        cut,
        block([0.0; 3], [0.01; 3]),
        tool,
        &BoolOptions::default(),
    )
    .expect("a hole")
}

/// A pin a little smaller than its hole: its side takes the hole's, grown
/// by the gap all round, and the two are one solid with no slit between.
#[test]
fn a_loose_pin_fills_its_hole() {
    let pin = rod(0.002995, [0.005, 0.005, 0.0], Vec3::Z, 0.015);
    let filled =
        boolean_with_options(BoolOperation::Union, holed(), pin, &within(1e-5)).expect("filled");
    assert!(
        filled.validate_all().is_empty(),
        "{:?}",
        filled.validate_all()
    );
    let snug = rod(0.003, [0.005, 0.005, 0.0], Vec3::Z, 0.015);
    let exact = boolean_with_options(BoolOperation::Union, holed(), snug, &BoolOptions::default())
        .expect("a pin that fits");
    assert_eq!(filled.faces.len(), exact.faces.len(), "as a pin that fits");
    assert!(
        (widest(&filled) - 5e-6).abs() < 1e-8,
        "{:e}",
        widest(&filled)
    );
}

/// The same with a round channel across the pin's end: that edge is no
/// circle, does not grow evenly, and is fitted anew.
#[test]
fn a_loose_pin_with_a_channel_across_its_end_fills_its_hole() {
    let pin = rod(0.002995, [0.005, 0.005, 0.0], Vec3::Z, 0.015);
    let channel = rod(0.001, [0.0, 0.005, 0.015], Vec3::new(1.0, 0.0, 0.0), 0.01);
    let pin = boolean_with_options(
        BoolOperation::Subtraction,
        pin,
        channel,
        &BoolOptions::default(),
    )
    .expect("a channel");
    let faces = pin.faces.len();
    let filled =
        boolean_with_options(BoolOperation::Union, holed(), pin, &within(1e-5)).expect("filled");
    assert!(
        filled.validate_all().is_empty(),
        "{:?}",
        filled.validate_all()
    );
    assert_eq!(filled.solid_regions().len(), 1);
    assert_eq!(
        filled.faces.len(),
        6 + faces,
        "the block's six and the pin's"
    );
}
