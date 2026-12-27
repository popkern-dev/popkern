use super::*;
use std::f64::consts::TAU;

fn wave(k: [f64; 5]) -> Wave {
    Wave(k.map(Interval::point))
}

/// Every sign change a dense scan sees is found, and every zero found is one.
#[test]
fn zeros_are_the_sign_changes_of_a_dense_scan() {
    let mut seed = 7_u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) as f64 / (1_u64 << 30) as f64 - 1.0
    };
    for _ in 0..400 {
        let w = wave(std::array::from_fn(|_| next()));
        let Ok(Zeros::At(zeros)) = w.zeros() else {
            panic!("solved");
        };
        let n = 20_000;
        let at = |i: usize| w.at((i as f64 + 0.37) * TAU / n as f64);
        let changes = (0..n).filter(|&i| at(i) * at((i + 1) % n) < 0.0).count();
        assert_eq!(zeros.iter().filter(|z| z.1).count(), changes, "{w:?}");
        for (theta, _) in zeros {
            assert!(w.at(theta).abs() < 1e-12, "{theta}: {}", w.at(theta));
        }
    }
}

/// A zero where the two halves of the turn meet is told once.
#[test]
fn a_zero_at_a_right_angle_is_one() {
    let cos = wave([0.0, 1.0, 0.0, 0.0, 0.0]);
    let Ok(Zeros::At(zeros)) = cos.zeros() else {
        panic!("solved");
    };
    assert_eq!(zeros.len(), 2, "{zeros:?}");
}

/// The product, the slope and the sum are what they say at any angle.
#[test]
fn waves_multiply_and_add_as_their_values_do() {
    let (a, b) = (Wave::first(0.3, -1.2, 0.7), Wave::first(-0.8, 0.4, 2.0));
    for i in 0..50 {
        let t = f64::from(i) * 0.13;
        assert!((a.product(b).at(t) - a.at(t) * b.at(t)).abs() < 1e-13);
        assert!((a.plus(b.times(2.0)).at(t) - a.at(t) - 2.0 * b.at(t)).abs() < 1e-13);
        let slope = (a.product(b).at(t + 1e-6) - a.product(b).at(t - 1e-6)) / 2e-6;
        assert!((a.product(b).slope().at(t) - slope).abs() < 1e-7);
    }
}
