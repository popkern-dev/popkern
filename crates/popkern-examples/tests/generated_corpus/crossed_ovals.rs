//! What two copies of one oval ball, one turned about its axis, give.
//!
//! The spline ball's x and y scales differ in every variant but the first,
//! so a turn is no symmetry of it: the two cross along four meridians, and
//! each stands out of the other in two lobes that meet at the poles. The
//! generator took the turn of the third variant for a symmetry, and its
//! scenes for one body lying on itself.

use std::f64::consts::{FRAC_PI_2, PI};

use super::judge::{Op, Want};
use super::operand::Kind;
use super::scene::Scene;

/// The y scale over the x scale of the spline ball's variant `k`
/// (`operand.rs`).
pub fn oval(k: u8) -> f64 {
    1.0 + 0.15 * f64::from(k)
}

/// The outcome of `op` on an oval ball of volume `volume` and its turned
/// copy; `None` where the scene is another, or the turn a symmetry.
pub fn want_crossed(scene: &Scene, op: Op, volume: f64) -> Option<Want> {
    let b = oval(scene.variant_a);
    let turn = scene.place_b[1][0].atan2(scene.place_b[0][0]);
    if scene.cell.a != Kind::B || b == 1.0 || turn.sin().abs() < 1e-9 {
        return None;
    }
    let common = shared(b, turn);
    Some(match op {
        Op::Union => Want::Body(Some(volume * (2.0 - common))),
        Op::Common => Want::Body(Some(volume * common)),
        Op::AminusB | Op::BminusA => Want::NonManifold,
    })
}

/// The part of the ellipse of half axes 1 and `b` its copy turned by `turn`
/// shares: they cross on the turn's bisector and square to it, and between
/// two crossings the one of the smaller sector is inside.
fn shared(b: f64, turn: f64) -> f64 {
    let sector = |from: f64| {
        let eccentric = |t: f64| t.sin().atan2(b * t.cos());
        let d = eccentric(from + FRAC_PI_2) - eccentric(from);
        d.rem_euclid(2.0 * PI)
    };
    let quarters = (0..4).map(|q| 0.5 * turn + FRAC_PI_2 * f64::from(q));
    let inner = quarters.map(|from| sector(from).min(sector(from - turn)));
    inner.sum::<f64>() / (2.0 * PI)
}

#[test]
fn the_shared_part_is_the_integral_of_the_nearer() {
    let (b, turn) = (1.3_f64, 2.476_f64);
    let squared = |t: f64| 1.0 / (t.cos().powi(2) + (t.sin() / b).powi(2));
    let n = 200_000;
    let sum: f64 = (0..n)
        .map(|i| (f64::from(i) + 0.5) * 2.0 * PI / f64::from(n))
        .map(|t| squared(t).min(squared(t - turn)))
        .sum();
    let integral = 0.5 * sum * 2.0 * PI / f64::from(n) / (PI * b);
    assert!((shared(b, turn) - integral).abs() < 1e-8);
    assert!((shared(b, PI) - 1.0).abs() < 1e-12);
}
