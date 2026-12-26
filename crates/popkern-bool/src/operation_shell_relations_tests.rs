use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;

use crate::error::BoolOperation;

/// The cube of side `side` with its low corner at `(at, 0, 0)` moved so its
/// middle stands on the x axis.
fn cube(side: f64, at: f64) -> BRep {
    BRep::unit_cube()
        .expect("cube builds")
        .transform(&Transform3::scale_uniform(side))
        .expect("scales")
        .transform(&Transform3::translation(at, -0.5 * side, -0.5 * side))
        .expect("moves")
}

fn volume(body: &BRep) -> f64 {
    if body.faces.is_empty() {
        return 0.0;
    }
    let sides: Vec<_> = body.faces.keys().map(|f| (f, 1.0)).collect();
    body.enclosed_signed_volume(&sides).expect("closed").abs()
}

/// The volumes of a ∪ b, a ∩ b, a − b and b − a, each result valid.
fn volumes(a: &BRep, b: &BRep) -> [f64; 4] {
    [
        (BoolOperation::Union, a, b),
        (BoolOperation::Intersection, a, b),
        (BoolOperation::Subtraction, a, b),
        (BoolOperation::Subtraction, b, a),
    ]
    .map(|(op, x, y)| {
        let r = crate::boolean(op, x.clone(), y.clone()).unwrap_or_else(|e| panic!("{op:?}: {e}"));
        assert!(r.validate().is_ok(), "{op:?}");
        volume(&r)
    })
}

fn assert_near(got: [f64; 4], want: [f64; 4]) {
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-9, "{got:?} is not {want:?}");
    }
}

/// Two lumps, one of them inside the other body. Recorded failing state: the
/// first lump's faces answered for both, and the common part was empty
/// (corpus FT-X3 3661).
#[test]
fn a_lump_inside_is_common_while_another_stands_apart() {
    let lumps =
        crate::boolean(BoolOperation::Union, cube(1.0, 0.0), cube(1.0, 10.0)).expect("two lumps");
    let round_the_second = cube(3.0, 9.0);
    assert_near(volumes(&lumps, &round_the_second), [28.0, 1.0, 1.0, 26.0]);
    let round_the_first = cube(3.0, -1.0);
    assert_near(volumes(&lumps, &round_the_first), [28.0, 1.0, 1.0, 26.0]);
}

/// A cube standing in a hollow one's material, round its cavity. Recorded
/// failing state: read as wholly inside, and the common part kept the cavity.
#[test]
fn a_body_round_a_cavity_is_not_inside_as_a_whole() {
    let hollow = crate::boolean(BoolOperation::Subtraction, cube(6.0, -3.0), cube(2.0, -1.0))
        .expect("hollow");
    let round = cube(4.0, -2.0);
    assert_near(volumes(&hollow, &round), [216.0, 56.0, 152.0, 8.0]);
}
