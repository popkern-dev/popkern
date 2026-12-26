//! The conditioning moves a ring by a fraction of itself, each axis by
//! its own.

use super::*;

/// The conditioned UV of a cylinder patch's ring: a side of
/// 1.5 rad and a wall `height` long, eight stations a side.
fn conditioned_patch(height: f64) -> Vec<(f64, f64)> {
    let n = 8;
    let at = |i: usize| i as f64 / n as f64;
    let mut uv = Vec::new();
    uv.extend((0..n).map(|i| (1.5 * at(i), 0.0)));
    uv.extend((0..n).map(|i| (1.5, height * at(i))));
    uv.extend((0..n).map(|i| (1.5 * (1.0 - at(i)), height)));
    uv.extend((0..n).map(|i| (0.0, height * (1.0 - at(i)))));
    let mut rings = vec![BoundaryRing {
        uv,
        pos: Vec::new(),
        sources: Vec::new(),
    }];
    condition_for_incircle(&mut rings);
    rings.remove(0).uv
}

/// A cylinder's chart is an angle by a length. One step for both axes,
/// read from the angle, moved the wall 2e-8 m along its axis whatever its
/// size: interior rows built between the conditioned rims sat 1e-5 mm off
/// a millimetre bore's own, and a solver cutting the mesh at a row's
/// height found slivers that thick (piano_hinge, FD3).
#[test]
fn a_smaller_wall_is_conditioned_by_as_much_less() {
    let (tall, short) = (conditioned_patch(1.0), conditioned_patch(1.0 / 1024.0));
    for (a, b) in tall.iter().zip(&short) {
        assert_eq!(a.0, b.0, "the angle");
        assert!(
            (a.1 / 1024.0 - b.1).abs() < 1e-18,
            "the height: {a:?} {b:?}"
        );
    }
}

/// The conditioning does what it is for: no station of a side falls
/// inside it, and none moves by more than a millionth of its axis.
#[test]
fn a_straight_side_is_bowed_outward() {
    for height in [1.0, 1e-3] {
        let uv = conditioned_patch(height);
        for i in 1..8 {
            let v = uv[8 + i];
            assert!(v.0 >= 1.5 && v.0 < 1.5 + 1e-6, "seam side {v:?}");
            let u = uv[i];
            assert!(u.1 <= 0.0 && u.1 > -1e-6 * height, "rim {u:?}");
        }
    }
}

/// A narrow notch in a wide face, its tip sampled nanometres apart: the
/// conditioning keeps the points in order. Recorded failing state: each
/// moved 1e-7 of the face's side, the ring crossing itself at the tip.
#[test]
fn a_notch_sampled_finely_at_its_tip_keeps_its_order() {
    let depth = 2.0e-8_f64;
    let arm: Vec<f64> = (0..28).map(|k| 1.0e-9 * 2.0_f64.powi(k)).collect();
    let at = |s: f64, side: f64| (s, side * (depth * s).sqrt());
    let mut uv = vec![(1.0, 2.0), (-2.0, 2.0), (-2.0, -2.0), (1.0, -2.0)];
    uv.extend(arm.iter().rev().map(|&s| at(s, -1.0)));
    uv.push((0.0, 0.0));
    uv.extend(arm.iter().map(|&s| at(s, 1.0)));
    let n = uv.len();
    let mut rings = [BoundaryRing {
        pos: vec![popkern_core::geometry::Point3::new(0.0, 0.0, 0.0); n],
        sources: Vec::new(),
        uv,
    }];
    condition_for_incircle(&mut rings);
    let tip = 4 + arm.len();
    let uv = &rings[0].uv;
    for k in 0..arm.len() - 1 {
        assert!(uv[tip + k + 1].0 > uv[tip + k].0, "upper arm at {k}");
        assert!(uv[tip - k - 1].0 > uv[tip - k].0, "lower arm at {k}");
        assert!(uv[tip + k + 1].1 > uv[tip - k - 1].1, "arms at {k}");
    }
}
