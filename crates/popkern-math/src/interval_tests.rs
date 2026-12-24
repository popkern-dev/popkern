use std::f64::consts::TAU;

use super::*;

/// Deterministic xorshift.
struct Rng(u64);

impl Rng {
    /// A number of either sign, between 2^-20 and 2^20 in size.
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        let exponent = 1023 - 20 + (self.0 >> 3) % 40;
        f64::from_bits((self.0 & (1 << 63)) | (exponent << 52) | ((self.0 >> 11) & ((1 << 52) - 1)))
    }
}

/// Whether `[lo, hi]` holds `near + rest`, a sum known exactly: `near` a
/// float beside both ends, so the differences below are exact.
fn holds(i: Interval, near: f64, rest: f64) -> bool {
    i.lo() - near <= rest && rest <= i.hi() - near
}

/// How many of `n` random sums `add` leaves outside its answer.
fn sums_lost(n: usize, add: impl Fn(f64, f64) -> Interval) -> usize {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let lost = |_: &usize| {
        let (a, b) = (rng.next(), rng.next());
        let sum = a + b;
        let away = sum - a;
        let rest = (a - (sum - away)) + (b - away);
        !holds(add(a, b), sum, rest)
    };
    (0..n).filter(lost).count()
}

/// Every operation holds the exact answer, read from the remainder the
/// rounding left. The control: an adder that rounds to nearest loses some.
#[test]
fn an_operation_holds_the_exact_answer() {
    let point = Interval::point;
    assert_eq!(sums_lost(100_000, |a, b| point(a) + point(b)), 0);
    assert_eq!(sums_lost(100_000, |a, b| point(a) - point(-b)), 0);
    assert!(sums_lost(100_000, |a, b| point(a + b)) > 10_000);
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    for _ in 0..100_000 {
        let (a, b) = (rng.next(), rng.next());
        let product = a * b;
        let rest = a.mul_add(b, -product);
        assert!(holds(point(a) * point(b), product, rest), "{a} x {b}");
        assert!(holds(point(a).scale(b), product, rest), "{a} x {b}");
        // To first order, far finer than the ulp the answer leaves.
        let quotient = a / b;
        let rest = (-quotient).mul_add(b, a) / b;
        assert!(holds(point(a) / point(b), quotient, rest), "{a} / {b}");
        let square = a * a;
        assert!(holds(point(a).sqr(), square, a.mul_add(a, -square)));
        let root = a.abs().sqrt();
        let rest = (-root).mul_add(root, a.abs()) / (2.0 * root);
        assert!(holds(point(a.abs()).sqrt(), root, rest), "root of {a}");
    }
}

/// The sum the kernel's second interval type missed.
#[test]
fn a_tenth_and_two_tenths_hold_their_sum() {
    let sum = Interval::point(0.1) + Interval::point(0.2);
    // Three tenths as these floats add up, exactly, in units of 2^-60.
    let unit = 2.0_f64.powi(60);
    let exact = (0.1 * unit) as i64 + (0.2 * unit) as i64;
    assert!((sum.lo() * unit) as i64 <= exact && exact <= (sum.hi() * unit) as i64);
    assert_ne!((0.3_f64.next_up() * unit) as i64, exact, "the rounded sum");
}

#[test]
fn a_pair_that_is_no_interval_says_why() {
    assert_eq!(
        Interval::try_new(2.0, 1.0),
        Err(IntervalError::Reversed { lo: 2.0, hi: 1.0 })
    );
    assert_eq!(
        Interval::try_new(f64::NAN, 1.0),
        Err(IntervalError::NotANumber)
    );
    assert_eq!(
        Interval::try_new(1.0, 2.0),
        Ok(Interval::spanning(2.0, 1.0))
    );
    assert_eq!(Interval::spanning(f64::NAN, 1.0), Interval::ENTIRE);
    let nothing = Interval::ENTIRE - Interval::ENTIRE;
    assert_eq!(nothing, Interval::ENTIRE);
    let over_zero = Interval::point(1.0) / Interval::spanning(-1.0, 1.0);
    assert_eq!(over_zero, Interval::ENTIRE);
}

#[test]
fn comparing_has_three_answers() {
    let of = Interval::spanning;
    assert_eq!(of(0.0, 1.0).compare(of(2.0, 3.0)), Relation::Below);
    assert_eq!(of(2.0, 3.0).compare(of(0.0, 1.0)), Relation::Above);
    assert_eq!(of(0.0, 1.0).compare(of(1.0, 3.0)), Relation::Overlapping);
    assert_eq!(
        of(0.0, 2.0).intersect(of(1.0, 3.0)),
        Some(of(1.0, 2.0)),
        "what both hold"
    );
    assert_eq!(
        of(0.0, 1.0).intersect(of(1.0, 3.0)),
        Some(Interval::point(1.0))
    );
    assert_eq!(of(0.0, 1.0).intersect(of(2.0, 3.0)), None);
    assert_eq!(of(0.0, 1.0).union(of(1.0, 3.0)), Some(of(0.0, 3.0)));
    assert_eq!(of(0.0, 1.0).union(of(2.0, 3.0)), None);
    assert_eq!(of(0.0, 1.0).hull(of(2.0, 3.0)), of(0.0, 3.0));
}

/// How many of the places tried in `[0, 1]`, each also split at, neither
/// half that `split` makes holds.
fn places_lost(split: impl Fn(Interval, f64) -> Option<(Interval, Interval)>) -> usize {
    let whole = Interval::spanning(0.0, 1.0);
    let place = |k: usize| k as f64 / 64.0;
    let pairs = (0..=64).flat_map(|at| (0..=64).map(move |root| (place(at), place(root))));
    pairs
        .filter(|&(at, root)| {
            split(whole, at).is_some_and(|(a, b)| !a.contains(root) && !b.contains(root))
        })
        .count()
}

/// No place is lost between two halves. The control: a splitter whose
/// right half starts one step late loses every place split at.
#[test]
fn a_split_keeps_the_place_it_splits_at() {
    assert_eq!(places_lost(Interval::split_at), 0);
    let late = |whole: Interval, at: f64| {
        let (left, right) = whole.split_at(at)?;
        let left = Interval::try_new(left.lo(), at.next_down()).ok()?;
        Some((
            left,
            right.intersect(Interval::spanning(at.next_up(), 2.0))?,
        ))
    };
    assert!(places_lost(late) > 60);
    assert_eq!(Interval::spanning(0.0, 1.0).split_at(1.5), None);
}

#[test]
fn an_angle_is_brought_into_its_period() {
    let turn = Interval::spanning(TAU, TAU.next_up());
    let far = Interval::spanning(20.0, 20.5);
    let PeriodSpan::Within(near) = far.within_period(0.0, turn) else {
        panic!("half a radian is no turn");
    };
    assert!(near.contains(20.0 - 3.0 * TAU) && near.contains(20.5 - 3.0 * TAU));
    assert!(near.width() < 0.5 + 1e-13);
    let below = Interval::spanning(-1.0, -0.5).within_period(0.0, turn);
    assert!(matches!(below, PeriodSpan::Within(i) if i.contains(TAU - 0.75)));
    let inside = Interval::spanning(1.0, 2.0);
    assert_eq!(inside.within_period(0.0, turn), PeriodSpan::Within(inside));
    for wide in [Interval::spanning(0.0, 7.0), Interval::ENTIRE] {
        assert_eq!(wide.within_period(0.0, turn), PeriodSpan::WholePeriod);
    }
}

/// At the inputs where the library's worst errors were found (Gladman,
/// Innocente, Mather and Zimmermann, "Accuracy of Mathematical Functions",
/// the Musl rows), the answer still holds the true value: worked out to
/// 120 digits, kept as the nearest float and what it leaves.
#[test]
fn a_transcendental_holds_its_worst_known_case() {
    type Case = (fn(Interval) -> Interval, u64, u64, u64);
    let cases: [Case; 4] = [
        (
            Interval::sin,
            0x4144_d84d_b080_b9fd,
            0x3fe6_e21c_4ff6_aec3,
            0x3c75_a9ac_d2fb_c1a3,
        ),
        (
            Interval::cos,
            0xc143_4e72_9fd0_8086,
            0x3fe6_a6a0_d6a1_7f0f,
            0x3c75_5bd9_6334_b03e,
        ),
        (
            Interval::atan,
            0x3fe6_2ff6_a168_2c25,
            0x3fe3_666b_15c8_756b,
            0xbc71_e37b_9567_c1db,
        ),
        (
            |x| Interval::tan_point(x.lo()),
            0x4143_f960_5aae_b51b,
            0xbfe9_678e_e5d6_4935,
            0x3c37_e0b8_dea6_fc67,
        ),
    ];
    for (k, (of, x, near, rest)) in cases.into_iter().enumerate() {
        let [x, near, rest] = [x, near, rest].map(f64::from_bits);
        assert!(holds(of(Interval::point(x)), near, rest), "case {k}");
    }
}

/// Sine and cosine against sums of their series in intervals, which lean
/// on no library.
#[test]
fn a_sine_meets_its_series() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let random = std::iter::repeat_with(|| rng.next()).filter(|x| x.abs() < 1.5);
    for x in random.take(5_000) {
        let at = Interval::point(x);
        let (sine, cosine) = series(x);
        assert!(at.sin().intersect(sine).is_some(), "sin {x}");
        assert!(at.cos().intersect(cosine).is_some(), "cos {x}");
        assert!(at.sin().width() < 1e-14 && sine.width() < 1e-14);
    }
}

/// Sine and cosine of `x` by their series, the rest after the last term
/// bounded by it.
fn series(x: f64) -> (Interval, Interval) {
    let at = Interval::point(x);
    let (mut sine, mut cosine) = (Interval::ZERO, Interval::ZERO);
    let mut term = Interval::point(1.0);
    for k in 0..28_u32 {
        match k % 4 {
            0 => cosine = cosine + term,
            1 => sine = sine + term,
            2 => cosine = cosine - term,
            _ => sine = sine - term,
        }
        term = term * at / Interval::point(f64::from(k + 1));
    }
    let rest = Interval::spanning(-term.mag(), term.mag());
    (sine + rest, cosine + rest)
}
