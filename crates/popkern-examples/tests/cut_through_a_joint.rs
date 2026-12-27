//! A plane cutting a body exactly along the joint of two of its curved
//! faces. Each face meets the plane in the whole ring round the joint, so
//! every arc of it is there twice.

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::topology::BRep;
use popkern_measure::body_volume;
use std::f64::consts::PI;

const RING: f64 = 0.005;
const WIRE: f64 = 0.0007;

fn block(z0: f64) -> BRep {
    let p = |x: f64, y: f64| Point3::new(x, y, z0);
    let corners = [
        p(-0.02, -0.02),
        p(0.02, -0.02),
        p(0.02, 0.02),
        p(-0.02, 0.02),
    ];
    BRep::prism(&corners, Vec3::Z, 0.04).expect("block")
}

/// The half of a ring of wire above or below `z = 0`, standing on it: one
/// foot at the origin, the other `yaw` round it from `side` along x.
fn arch(side: f64, above: bool, yaw: f64) -> BRep {
    let ring = BRep::torus(RING, WIRE).expect("ring");
    let stood = Transform3::rotation_z(yaw)
        .compose(&Transform3::translation(side * RING, 0.0, 0.0))
        .compose(&Transform3::rotation_x(PI / 2.0));
    let ring = ring.transform(&stood).expect("stood up");
    let half = block(if above { 0.0 } else { -0.04 });
    boolean(BoolOperation::Intersection, ring, half).expect("half a ring")
}

/// Recorded failing state: "the result does not close … an edge has a face
/// on one side only", as five solids of an imported jack-in-the-box refused.
#[test]
fn an_s_of_two_half_rings_is_cut_at_their_joint() {
    for yaw in [0.0, 0.1, 0.436, 1.1] {
        let (first, second) = (arch(-1.0, true, 0.0), arch(1.0, false, yaw));
        let half = body_volume(&first).expect("volume");
        let wire = boolean(BoolOperation::Union, first, second).expect("one wire");
        for op in [BoolOperation::Intersection, BoolOperation::Subtraction] {
            let part = boolean(op, wire.clone(), block(0.0))
                .unwrap_or_else(|e| panic!("{op:?}, turned {yaw}: {e}"));
            part.validate().expect("valid");
            let volume = body_volume(&part).expect("volume");
            assert!(
                (volume - half).abs() < 1e-9 * half,
                "{op:?}, turned {yaw}: {volume:e} for {half:e}"
            );
        }
    }
}
