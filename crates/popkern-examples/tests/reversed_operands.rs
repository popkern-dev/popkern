//! A body turned and then reversed, or reversed and then turned, is the same
//! body inside out: a boolean reads both alike (PK-1088).

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;
use popkern_measure::body_volume;

#[test]
fn a_reversed_body_cuts_the_same_whenever_it_was_reversed() {
    let place = Transform3::translation(0.4, 0.3, 0.2)
        .compose(&Transform3::rotation_z(0.3))
        .compose(&Transform3::rotation_y(0.7));
    let cube = BRep::unit_cube().expect("cube");
    for (name, body) in [
        ("cube", BRep::unit_cube()),
        ("rod", BRep::cylinder(0.5, 1.0)),
        ("ball", BRep::sphere(0.6)),
        ("cone", BRep::cone(0.5, 1.0)),
    ] {
        let body = body.expect(name);
        let turned = body.transform(&place).expect("turned");
        let mut after = turned.clone();
        after.reverse_body_orientation();
        let mut before = body.clone();
        before.reverse_body_orientation();
        let before = before.transform(&place).expect("turned");
        for op in [
            BoolOperation::Union,
            BoolOperation::Intersection,
            BoolOperation::Subtraction,
        ] {
            let measure = |a: &BRep| {
                let made = boolean(op, a.clone(), cube.clone()).expect(name);
                body_volume(&made).expect("volume").abs()
            };
            let want = measure(&turned);
            for (when, got) in [("after", measure(&after)), ("before", measure(&before))] {
                assert!(
                    (got - want).abs() < 1e-9,
                    "{name} reversed {when} the turn, {op:?}: {got} for {want}"
                );
            }
        }
    }
}
