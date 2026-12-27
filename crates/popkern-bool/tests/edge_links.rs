//! What a boolean says when pieces that are one edge are not said to be: a
//! file of its own, since the mechanism is turned off for every thread.

use popkern_bool::{BoolError, BoolOperation, SideFault, boolean};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::topology::BRep;

/// A block of `size` with its low corner at `at`.
fn block(at: [f64; 3], size: [f64; 3]) -> BRep {
    let p = |x: f64, y: f64| Point3::new(at[0] + x * size[0], at[1] + y * size[1], at[2]);
    let base = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
    BRep::prism(&base, Vec3::Z, size[2]).expect("a block")
}

/// A rod standing flush in a block shares arcs of its rims with crossings
/// that run along them, and two blocks with a side in common share stretches
/// of edges. With the links that say so dropped the boolean refuses, naming
/// the edge: it never serves a body with an edge open.
#[test]
fn a_dropped_link_is_refused_and_not_served() {
    let rod = BRep::cylinder(0.005, 0.01).expect("a rod");
    let scenes = [
        (rod, block([0.0; 3], [0.02, 0.02, 0.01])),
        (
            block([0.0; 3], [0.01; 3]),
            block([0.005, 0.0, 0.005], [0.01; 3]),
        ),
    ];
    for (a, b) in scenes {
        for op in [BoolOperation::Union, BoolOperation::Intersection] {
            let run = || boolean(op, a.clone(), b.clone());
            let whole = run().expect("served with its links");
            assert!(whole.validate_all().is_empty());
            match with_disabled(&[Mechanism::EdgeLinks], run) {
                Err(BoolError::UnmatchedSide { fault, .. }) => {
                    assert_eq!(fault, SideFault::LeftOver, "{op:?}");
                }
                other => panic!("{op:?}: {:?}", other.map(|b| b.faces.len())),
            }
        }
    }
}
