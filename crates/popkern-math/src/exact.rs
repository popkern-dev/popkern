//! Exact sums and products of floating point numbers.
//!
//! A sum or product of two floats is not a float, but it is exactly two:
//! the rounded answer and what the rounding left out. [`Exact`] keeps a
//! number as such a list, smallest first, no two overlapping, so the last
//! one has the sign of the whole (Shewchuk, 1997).
//!
//! The one limit is range. What a product under about 1e-290 leaves out can
//! itself be too small for a float, and a large enough product has no
//! float at all. The number keeps how much it may have lost that way, and
//! its [`sign`](Exact::sign) is `None`, never a guess, where that could
//! have been all of it.

use std::cmp::Ordering;
use std::ops::{Add, Mul, Neg, Sub};

/// Below this the rounding of a product may not fit a float: 2^-968, the
/// smallest normal float times 2^54.
const SMALLEST_PRODUCT: f64 = 3.2e-292;

/// The least float, and so the most such a product loses.
const LEAST: f64 = f64::from_bits(1);

/// A number worked out with no rounding.
#[derive(Debug, Clone, PartialEq)]
pub struct Exact {
    /// The parts, smallest first; none for zero.
    parts: Vec<f64>,
    /// The most it may be off by: zero but at the ends of the floats' range.
    lost: f64,
}

/// `a + b` and what its rounding left out.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let from_b = sum - a;
    (sum, (a - (sum - from_b)) + (b - from_b))
}

/// The sum of two losses, rounded up; without bound where either has none.
fn sum_up(a: f64, b: f64) -> f64 {
    let sum = a + b;
    if sum == 0.0 {
        0.0
    } else if sum.is_nan() {
        f64::INFINITY
    } else {
        sum.next_up()
    }
}

impl Exact {
    /// The number `x`.
    pub fn new(x: f64) -> Self {
        Self {
            parts: if x == 0.0 { Vec::new() } else { vec![x] },
            lost: if x.is_finite() { 0.0 } else { f64::INFINITY },
        }
    }

    /// `a - b`.
    pub fn difference(a: f64, b: f64) -> Self {
        Self::new(a) - Self::new(b)
    }

    /// `a * b`.
    pub fn product(a: f64, b: f64) -> Self {
        let rounded = a * b;
        let left_out = a.mul_add(b, -rounded);
        let nothing = a == 0.0 || b == 0.0;
        let mut out = Self::new(left_out);
        out.grow(rounded);
        if !nothing && rounded.abs() < SMALLEST_PRODUCT {
            out.lost = sum_up(out.lost, LEAST);
        }
        out
    }

    /// The number times itself.
    pub fn square(&self) -> Self {
        self.clone() * self.clone()
    }

    /// Its sign. `None` where what was lost at the end of the floats' range
    /// could change it.
    pub fn sign(&self) -> Option<Ordering> {
        let top = self.top();
        // The parts below the top are less than half of it together.
        let clear = self.lost == 0.0 || 0.5 * top.abs() > self.lost;
        clear.then(|| top.total_cmp(&0.0))
    }

    /// Its parts, smallest first.
    pub(crate) fn parts(&self) -> &[f64] {
        &self.parts
    }

    /// The largest part; zero for zero.
    fn top(&self) -> f64 {
        match self.parts.last() {
            Some(top) => *top,
            None => 0.0,
        }
    }

    /// No less than its size.
    fn size(&self) -> f64 {
        2.0 * self.top().abs()
    }

    /// Adds one float.
    fn grow(&mut self, x: f64) {
        let mut carried = x;
        self.parts.retain_mut(|part| {
            let (sum, left_out) = two_sum(carried, *part);
            carried = sum;
            *part = left_out;
            left_out != 0.0
        });
        if carried != 0.0 {
            self.parts.push(carried);
        }
        if !carried.is_finite() {
            self.lost = f64::INFINITY;
        }
    }
}

impl Add for Exact {
    type Output = Self;
    fn add(mut self, other: Self) -> Self {
        self.lost = sum_up(self.lost, other.lost);
        for part in other.parts {
            self.grow(part);
        }
        self
    }
}

impl Neg for Exact {
    type Output = Self;
    fn neg(mut self) -> Self {
        for part in &mut self.parts {
            *part = -*part;
        }
        self
    }
}

impl Sub for Exact {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + -other
    }
}

impl Mul for Exact {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let mut out = Self::new(0.0);
        if self.lost > 0.0 || other.lost > 0.0 {
            let across = sum_up(self.lost * other.size(), other.lost * self.size());
            // Rounded to nothing, it is still something.
            out.lost = sum_up(across, self.lost * other.lost) + LEAST;
        }
        for a in &self.parts {
            for b in &other.parts {
                out = out + Self::product(*a, *b);
            }
        }
        out
    }
}

#[cfg(test)]
#[path = "exact_tests.rs"]
mod tests;
