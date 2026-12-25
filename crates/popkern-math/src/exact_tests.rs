use std::cmp::Ordering;

use super::Exact;

#[test]
fn nothing_is_rounded_away() {
    // 1e16 + 1 - 1e16, and 0.1 + 0.2 against the float 0.3.
    let kept = Exact::new(1e16) + Exact::new(1.0) - Exact::new(1e16);
    assert_eq!(kept, Exact::new(1.0));
    let over = Exact::new(0.1) + Exact::new(0.2) - Exact::new(0.3);
    assert_eq!(over.sign(), Some(Ordering::Greater));
    // Whichever is the larger.
    for (a, b) in [(1.0, 1e-30), (1e-30, 1.0)] {
        let back = Exact::difference(a, b) - Exact::new(a) + Exact::new(b);
        assert_eq!(back.sign(), Some(Ordering::Equal), "{a} {b}");
    }
}

#[test]
fn an_identity_holds_to_the_last_digit() {
    // (a + b)(a - b) = a² - b², for numbers with nothing in common.
    let numbers = [0.1, 1.0 / 3.0, 1e9 + 0.7, -7e-11, std::f64::consts::PI];
    for a in numbers {
        for b in numbers {
            let sum = Exact::new(a) + Exact::new(b);
            let left = sum * Exact::difference(a, b);
            let right = Exact::new(a).square() - Exact::product(b, b);
            assert_eq!((left.clone() - right.clone()).sign(), Some(Ordering::Equal));
            // One part in 1e40 more, and it does not.
            let more = right + Exact::product(1e-40, a);
            let sign = (left - more).sign();
            assert_eq!(sign, Some((-a).total_cmp(&0.0)), "{a} {b}");
        }
    }
}

#[test]
fn the_ends_of_the_range_are_told() {
    let tiny = Exact::product(1e-170, 1e-170);
    assert_eq!(tiny.sign(), None, "it may be anything that small");
    // It cannot change the sign of something larger.
    assert_eq!(
        (tiny.clone() + Exact::new(1.0)).sign(),
        Some(Ordering::Greater)
    );
    assert_eq!((tiny * Exact::new(1e200)).sign(), None);
    for wild in [
        Exact::product(1e200, 1e200),
        Exact::new(f64::NAN),
        Exact::new(f64::INFINITY) * Exact::new(0.0),
        Exact::new(f64::MAX) + Exact::new(f64::MAX),
    ] {
        assert_eq!(wild.sign(), None, "{wild:?}");
        assert_eq!((wild + Exact::new(1.0)).sign(), None);
    }
    assert_eq!(Exact::product(0.0, 1e-300).sign(), Some(Ordering::Equal));
}
