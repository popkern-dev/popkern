//! Interval arithmetic: a number held as "between here and here", never
//! too narrow.
//!
//! Every IEEE-754 basic operation (`+ − × ÷ √`) is correctly rounded
//! to nearest, so the exact result lies within half an ulp of the
//! computed one; stepping the lower end one ulp down and the upper
//! end one ulp up therefore encloses it. Transcendentals come from the
//! pinned [`libm`] crate, which is not correctly rounded: their
//! enclosures are widened by [`TRIG_ULPS`] ulps plus [`TRIG_ABS_SLACK`].
//! That is an assumption, not a proof: the worst errors found for the
//! algorithms it ports are 0.83 ulp for sine and cosine, 0.86 for the
//! arctangent and 1.02 for the tangent.
//!
//! An operation with no answer (infinity less infinity, a division by an
//! interval that holds zero) is [`Interval::ENTIRE`], which says nothing.
//! An interval is never empty, never reversed and never holds a NaN: what
//! could make one returns a named result instead ([`IntervalError`],
//! `None`, [`PeriodSpan`]).
//!
//! The same bits come out on every target. `f64::min` and `max` may
//! answer either zero for `+0` and `−0`, and `powi` has no specified
//! precision, so neither is used on an end.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::ops::{Add, Div, Mul, Neg, Sub};

use crate::PortableMath;

/// Ulps of widening applied to every libm transcendental.
pub const TRIG_ULPS: u32 = 4;

/// Absolute widening applied to every libm transcendental, covering
/// results that underflow to subnormals.
pub const TRIG_ABS_SLACK: f64 = 1e-300;

/// A closed interval `[lo, hi]` of reals, enclosing an unknown value.
/// `lo ≤ hi`; an end may be infinite (no bound on that side).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    lo: f64,
    hi: f64,
}

/// Why two ends make no interval.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum IntervalError {
    /// The lower end is above the upper.
    #[error("an interval from {lo} down to {hi}")]
    Reversed {
        /// The end given as the lower.
        lo: f64,
        /// The end given as the upper.
        hi: f64,
    },
    /// An end is not a number.
    #[error("an interval end that is not a number")]
    NotANumber,
}

/// Where one interval lies of another. There is no `<`: the third answer
/// has to be met.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Relation {
    /// Every value is below every value of the other.
    Below,
    /// Every value is above every value of the other.
    Above,
    /// They share a value: their order is not known. Touching ends do.
    Overlapping,
}

/// An interval of a periodic parameter brought into one period.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PeriodSpan {
    /// It starts in the period asked for (its end may reach past it).
    Within(Interval),
    /// It is a period wide or more: every place of the period.
    WholePeriod,
}

/// The smaller; the first of equal ones (`+0` and `−0` among them).
#[inline]
fn smaller(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// The larger; the first of equal ones.
#[inline]
fn larger(a: f64, b: f64) -> f64 {
    if b > a { b } else { a }
}

#[inline]
fn down(x: f64) -> f64 {
    x.next_down()
}

#[inline]
fn up(x: f64) -> f64 {
    x.next_up()
}

impl Interval {
    /// The whole real line: the result of any unrepresentable
    /// operation.
    pub const ENTIRE: Interval = Interval {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };

    /// Exactly zero.
    pub const ZERO: Interval = Interval { lo: 0.0, hi: 0.0 };

    /// The degenerate interval `[x, x]` (exact: `x` is a float).
    #[inline]
    pub fn point(x: f64) -> Interval {
        if x.is_nan() {
            Interval::ENTIRE
        } else {
            Interval { lo: x, hi: x }
        }
    }

    /// `[lo, hi]`.
    ///
    /// # Errors
    /// [`IntervalError`] when the ends are the wrong way round or one is
    /// not a number.
    pub fn try_new(lo: f64, hi: f64) -> Result<Interval, IntervalError> {
        if lo.is_nan() || hi.is_nan() {
            Err(IntervalError::NotANumber)
        } else if lo > hi {
            Err(IntervalError::Reversed { lo, hi })
        } else {
            Ok(Interval { lo, hi })
        }
    }

    /// The least interval holding both `a` and `b`, whichever is the
    /// larger (a parameter range that may run backwards);
    /// [`Interval::ENTIRE`] when either is not a number.
    pub fn spanning(a: f64, b: f64) -> Interval {
        if a.is_nan() || b.is_nan() {
            Interval::ENTIRE
        } else {
            Interval {
                lo: smaller(a, b),
                hi: larger(a, b),
            }
        }
    }

    /// The lower end.
    pub fn lo(self) -> f64 {
        self.lo
    }

    /// The upper end.
    pub fn hi(self) -> f64 {
        self.hi
    }

    /// Where this interval lies of `other`.
    pub fn compare(self, other: Interval) -> Relation {
        if self.hi < other.lo {
            Relation::Below
        } else if self.lo > other.hi {
            Relation::Above
        } else {
            Relation::Overlapping
        }
    }

    /// What both hold; `None` when they share no value.
    pub fn intersect(self, other: Interval) -> Option<Interval> {
        match self.compare(other) {
            Relation::Below | Relation::Above => None,
            Relation::Overlapping => Some(Interval {
                lo: larger(self.lo, other.lo),
                hi: smaller(self.hi, other.hi),
            }),
        }
    }

    /// What either holds; `None` when there is a gap between them, which
    /// [`Self::hull`] would add.
    pub fn union(self, other: Interval) -> Option<Interval> {
        match self.compare(other) {
            Relation::Below | Relation::Above => None,
            Relation::Overlapping => Some(self.hull(other)),
        }
    }

    /// The parts up to `at` and from `at` on, both holding `at` itself: a
    /// root there is in one of them. `None` when `at` is outside.
    pub fn split_at(self, at: f64) -> Option<(Interval, Interval)> {
        self.contains(at).then_some((
            Interval {
                lo: self.lo,
                hi: at,
            },
            Interval {
                lo: at,
                hi: self.hi,
            },
        ))
    }

    /// This interval of a parameter repeating every `period` (above zero;
    /// an interval, since `2π` is no float), shifted by whole periods to
    /// start in the period that starts at `start`, to rounding. The shift
    /// is rounded outward like any other sum. An unbounded interval, or
    /// one a period wide, is every place.
    pub fn within_period(self, start: f64, period: Interval) -> PeriodSpan {
        if !self.is_finite() || self.width() >= period.lo {
            return PeriodSpan::WholePeriod;
        }
        let turns = ((self.lo - start) / period.mid()).floor();
        if turns == 0.0 {
            return PeriodSpan::Within(self);
        }
        PeriodSpan::Within(self - period.scale(turns))
    }

    /// Outward-rounded enclosure of a correctly rounded result pair.
    #[inline]
    fn outward(lo: f64, hi: f64) -> Interval {
        if lo.is_nan() || hi.is_nan() {
            Interval::ENTIRE
        } else {
            Interval {
                lo: down(lo),
                hi: up(hi),
            }
        }
    }

    /// True when both ends are finite.
    pub fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }

    /// Width `hi − lo` (rounded up).
    pub fn width(self) -> f64 {
        up(self.hi - self.lo)
    }

    /// Midpoint (a float inside the interval when it is finite).
    pub fn mid(self) -> f64 {
        let m = 0.5 * self.lo + 0.5 * self.hi;
        m.clamp(self.lo, self.hi)
    }

    /// Largest absolute value in the interval.
    pub fn mag(self) -> f64 {
        larger(self.lo.abs(), self.hi.abs())
    }

    /// Smallest absolute value in the interval (0 when it contains 0).
    pub fn mig(self) -> f64 {
        if self.contains_zero() {
            0.0
        } else {
            smaller(self.lo.abs(), self.hi.abs())
        }
    }

    /// True when `x` lies in the interval.
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }

    /// True when 0 lies in the interval.
    pub fn contains_zero(self) -> bool {
        self.contains(0.0)
    }

    /// Smallest interval containing both, and the gap between them where
    /// they do not meet.
    pub fn hull(self, other: Interval) -> Interval {
        Interval {
            lo: smaller(self.lo, other.lo),
            hi: larger(self.hi, other.hi),
        }
    }

    /// `x²`, tighter than `x · x` when the interval contains 0.
    pub fn sqr(self) -> Interval {
        let (a, b) = (self.lo * self.lo, self.hi * self.hi);
        if self.contains_zero() {
            Interval {
                lo: 0.0,
                hi: up(larger(a, b)),
            }
        } else {
            let out = Interval::outward(smaller(a, b), larger(a, b));
            Interval {
                lo: larger(out.lo, 0.0),
                hi: out.hi,
            }
        }
    }

    /// `√x` over the non-negative part. A caller passes an interval
    /// whose true value is known to be non-negative (a sum of
    /// squares); a wholly negative interval yields [`Interval::ENTIRE`].
    pub fn sqrt(self) -> Interval {
        if self.hi < 0.0 || self.lo.is_nan() || self.hi.is_nan() {
            return Interval::ENTIRE;
        }
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            larger(down(self.lo.sqrt()), 0.0)
        };
        Interval {
            lo,
            hi: up(self.hi.sqrt()),
        }
    }

    /// `|x|`.
    pub fn abs(self) -> Interval {
        if self.contains_zero() {
            Interval {
                lo: 0.0,
                hi: self.mag(),
            }
        } else {
            Interval {
                lo: self.mig(),
                hi: self.mag(),
            }
        }
    }

    /// `1 / x`; [`Interval::ENTIRE`] when the interval contains 0.
    pub fn recip(self) -> Interval {
        if self.contains_zero() {
            return Interval::ENTIRE;
        }
        let (a, b) = (1.0 / self.hi, 1.0 / self.lo);
        Interval::outward(smaller(a, b), larger(a, b))
    }

    /// `k · x` for an exact float `k`.
    pub fn scale(self, k: f64) -> Interval {
        self * Interval::point(k)
    }

    fn from_candidates(values: &[f64]) -> Interval {
        if values.iter().any(|x| x.is_nan()) {
            return Interval::ENTIRE;
        }
        let lo = values.iter().copied().fold(f64::INFINITY, smaller);
        let hi = values.iter().copied().fold(f64::NEG_INFINITY, larger);
        Interval::outward(lo, hi)
    }

    /// Widen a libm result by the documented transcendental slack.
    fn widen_libm(lo: f64, hi: f64) -> Interval {
        let (mut lo, mut hi) = (lo, hi);
        for _ in 0..TRIG_ULPS {
            lo = down(lo);
            hi = up(hi);
        }
        Interval::spanning(lo - TRIG_ABS_SLACK, hi + TRIG_ABS_SLACK)
    }

    /// `sin x`, enclosing every extremum the interval may contain.
    pub fn sin(self) -> Interval {
        // sin x = cos(x − π/2); the shift is exact enough only as an
        // interval, so do it outward-rounded.
        Interval::cos(self - Interval::point(FRAC_PI_2).hull(Interval::point(FRAC_PI_2.next_up())))
    }

    /// `cos x`, enclosing every extremum the interval may contain.
    ///
    /// The maxima of `cos` lie at `2kπ` and the minima at `(2k+1)π`.
    /// An extremum is included whenever it could lie in the interval
    /// given the rounding of `k·π` (a slack of `1e-12·(1 + |x|)`),
    /// which may widen but never narrows the enclosure.
    pub fn cos(self) -> Interval {
        if !self.is_finite() || self.width() >= TAU {
            return Interval::spanning(-1.0, 1.0);
        }
        let (a, b) = (self.lo.pcos(), self.hi.pcos());
        let mut enc = Interval::widen_libm(smaller(a, b), larger(a, b));
        let slack = 1e-12 * (1.0 + self.mag());
        let first = ((self.lo - slack) / PI).ceil() as i64;
        let last = ((self.hi + slack) / PI).floor() as i64;
        for k in first..=last {
            if k.rem_euclid(2) == 0 {
                enc.hi = 1.0;
            } else {
                enc.lo = -1.0;
            }
        }
        Interval::spanning(larger(enc.lo, -1.0), smaller(enc.hi, 1.0))
    }

    /// `atan x` (monotone increasing).
    pub fn atan(self) -> Interval {
        if self.lo.is_nan() || self.hi.is_nan() {
            return Interval::ENTIRE;
        }
        let enc = Interval::widen_libm(self.lo.patan(), self.hi.patan());
        Interval::spanning(
            larger(enc.lo, -FRAC_PI_2.next_up()),
            smaller(enc.hi, FRAC_PI_2.next_up()),
        )
    }

    /// `tan x` for a point argument (used on constant half-angles).
    pub fn tan_point(x: f64) -> Interval {
        let t = x.ptan();
        Interval::widen_libm(t, t)
    }
}

impl Add for Interval {
    type Output = Interval;
    #[inline]
    fn add(self, rhs: Interval) -> Interval {
        Interval::outward(self.lo + rhs.lo, self.hi + rhs.hi)
    }
}

impl Sub for Interval {
    type Output = Interval;
    #[inline]
    fn sub(self, rhs: Interval) -> Interval {
        Interval::outward(self.lo - rhs.hi, self.hi - rhs.lo)
    }
}

impl Neg for Interval {
    type Output = Interval;
    #[inline]
    fn neg(self) -> Interval {
        Interval {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}

impl Mul for Interval {
    type Output = Interval;
    #[inline]
    fn mul(self, rhs: Interval) -> Interval {
        // 0 · ∞ is NaN; an infinite end only arises from ENTIRE, so
        // the product is ENTIRE unless one factor is exactly [0, 0].
        if self == Interval::point(0.0) || rhs == Interval::point(0.0) {
            return Interval::point(0.0);
        }
        if let Some((lo, hi)) = self.product_ends(rhs)
            && (lo - hi).is_finite()
        {
            return Interval::outward(lo, hi);
        }
        Interval::from_candidates(&[
            self.lo * rhs.lo,
            self.lo * rhs.hi,
            self.hi * rhs.lo,
            self.hi * rhs.hi,
        ])
    }
}

impl Div for Interval {
    type Output = Interval;
    /// `self / other`; [`Interval::ENTIRE`] when `other` contains 0.
    fn div(self, other: Interval) -> Interval {
        if other.contains_zero() {
            return Interval::ENTIRE;
        }
        let quotients = [
            self.lo / other.lo,
            self.lo / other.hi,
            self.hi / other.lo,
            self.hi / other.hi,
        ];
        Interval::from_candidates(&quotients)
    }
}

#[path = "interval_product.rs"]
mod product;

#[cfg(test)]
#[path = "interval_tests.rs"]
mod tests;
