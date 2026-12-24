//! Real roots of an equation of degree one to four in a window, with how
//! sure each is.
//!
//! The coefficients are intervals, since they were measured or rounded:
//! an answer holds for every equation they allow. A root comes back as a
//! bracket, [`Certainty::Simple`] where every such equation has exactly
//! one root in it, else a [`Certainty::Cluster`] of at most so many, which
//! these coefficients cannot tell apart: a touch, two crossings close
//! together, or a near miss. The solver never says "a double root", which
//! rounded coefficients cannot show. The caller judges a cluster by
//! distance.
//!
//! # Method
//!
//! On a piece of the window the equation is written by its Bernstein
//! coefficients. How often they change sign bounds how many roots the
//! piece holds: none, exactly one, or at most that many (Descartes' rule).
//! A piece not settled is split. Where the equation cannot be told from
//! zero at the split, a bracket is grown round the place until it can be
//! at both its ends. A piece on which the equation is nowhere told from
//! zero is a cluster, and so is one narrower than the window's rounding,
//! so splitting ends.
//!
//! The coefficients of each piece are worked out from the equation itself,
//! not from the piece it was split off, so rounding does not add up. Only
//! `+ − ×` are used, and the division and root of the quick quadratic.

use crate::interval::Interval;

#[path = "roots_round.rs"]
mod round;
#[path = "roots_search.rs"]
mod search;

pub use round::{CirclesMeet, circles_meet, half_chord, half_chord_or_touch};

use search::Search;

/// The highest degree solved.
pub const MAX_DEGREE: usize = 4;

/// What is known of the roots in a bracket.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Certainty {
    /// Exactly one real root, crossing zero.
    Simple,
    /// A few real roots, or none, that cannot be told apart.
    Cluster {
        /// The most there can be, with multiplicity.
        count: usize,
        /// Whether there is one at least: the equation changes sign over
        /// the bracket.
        crosses: bool,
    },
}

/// Where a root is, or a few that cannot be told apart. It may reach a
/// little past the window.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bracket {
    /// Every root meant lies in here.
    pub span: Interval,
    /// How many there are.
    pub certainty: Certainty,
}

impl Bracket {
    /// The one place to answer for the bracket: its middle where the root
    /// is simple. Of `count` roots that cannot be told apart, the place
    /// they gather round, a root of the derivative of one order less. That
    /// one is as sharp as a simple root, where the bracket of a touch is
    /// 1e-8 of the numbers' size wide.
    pub fn place(&self, coefficients: &[Interval]) -> f64 {
        let Certainty::Cluster { count, .. } = self.certainty else {
            return self.span.mid();
        };
        let mut derived = coefficients.to_vec();
        for _ in 1..count {
            derived = derivative(&derived);
        }
        match real_roots(&derived, self.span) {
            Ok(Roots::Brackets(found)) => {
                let middle = self.span.mid();
                let places = found
                    .iter()
                    .map(|b| b.span.mid().clamp(self.span.lo(), self.span.hi()));
                places
                    .min_by(|a, b| (a - middle).abs().total_cmp(&(b - middle).abs()))
                    .unwrap_or(middle)
            }
            Ok(Roots::Everywhere) | Err(_) => self.span.mid(),
        }
    }
}

/// The coefficients of the derivative.
pub fn derivative(coefficients: &[Interval]) -> Vec<Interval> {
    let terms = coefficients.iter().enumerate().skip(1);
    terms.map(|(k, c)| c.scale(k as f64)).collect()
}

/// The roots of an equation in a window.
#[derive(Debug, Clone, PartialEq)]
pub enum Roots {
    /// Every coefficient may be zero: every place may be a root.
    Everywhere,
    /// The brackets, in order; none where the equation has no root.
    Brackets(Vec<Bracket>),
}

/// Why an equation was not solved.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum RootError {
    /// There are no coefficients, or more than degree four has.
    #[error("an equation of {coefficients} coefficients; one to five are solved")]
    Degree {
        /// How many were given.
        coefficients: usize,
    },
    /// A coefficient or an end of the window has no bound.
    #[error("a coefficient or the window has no bound")]
    Unbounded,
    /// The pieces ran out.
    #[error("the roots were not settled in {pieces} pieces")]
    Unfinished {
        /// How many were looked at.
        pieces: usize,
    },
}

/// The real roots in `window` of `c₀ + c₁x + c₂x² + …`, for every value
/// the coefficients allow.
///
/// # Errors
/// [`RootError`], never a guess.
pub fn real_roots(coefficients: &[Interval], window: Interval) -> Result<Roots, RootError> {
    if coefficients.is_empty() || coefficients.len() > MAX_DEGREE + 1 {
        return Err(RootError::Degree {
            coefficients: coefficients.len(),
        });
    }
    if !window.is_finite() || coefficients.iter().any(|c| !c.is_finite()) {
        return Err(RootError::Unbounded);
    }
    if coefficients.iter().all(|c| c.contains_zero()) {
        return Ok(Roots::Everywhere);
    }
    if let [c, b, a] = *coefficients
        && let Some(found) = clear_quadratic(c, b, a, window)
    {
        return Ok(Roots::Brackets(found));
    }
    let halve = |piece: Interval| piece.split_at(piece.mid());
    Search {
        equation: coefficients,
        window,
        split: halve,
    }
    .run()
    .map(Roots::Brackets)
}

/// The places to answer for the real roots in `window`, in order: one for
/// each bracket (see [`Bracket::place`]).
///
/// # Errors
/// [`RootError`], as [`real_roots`]; an equation that may be zero
/// everywhere has no places.
pub fn root_places(coefficients: &[Interval], window: Interval) -> Result<Vec<f64>, RootError> {
    Ok(match real_roots(coefficients, window)? {
        Roots::Everywhere => Vec::new(),
        Roots::Brackets(found) => found.iter().map(|b| b.place(coefficients)).collect(),
    })
}

/// An interval holding every real root (Cauchy's bound), for an equation
/// with no natural window. `None` when the leading coefficient may be
/// zero: a root may then lie anywhere.
pub fn window_of_every_root(coefficients: &[Interval]) -> Option<Interval> {
    let (lead, rest) = coefficients.split_last()?;
    let least = lead.mig();
    let most = rest.iter().map(|c| c.mag()).fold(0.0, f64::max);
    let bound = (Interval::point(most) / Interval::point(least) + Interval::point(1.0)).hi();
    (least > 0.0 && bound.is_finite()).then(|| Interval::spanning(-bound, bound))
}

/// A quadratic whose two roots, or their absence, is clear from its
/// discriminant. `None` when it is not.
fn clear_quadratic(
    c: Interval,
    b: Interval,
    a: Interval,
    window: Interval,
) -> Option<Vec<Bracket>> {
    let discriminant = b.sqr() - (a * c).scale(4.0);
    if a.contains_zero() || !discriminant.is_finite() || discriminant.contains_zero() {
        return None;
    }
    if discriminant.hi() < 0.0 {
        return Some(Vec::new());
    }
    let root = discriminant.sqrt();
    // Added to the root of its own sign, `b` loses no digits.
    let far = if b.hi() < 0.0 { root - b } else { -(root + b) };
    let mut spans = if b.contains_zero() {
        [(root - b) / a.scale(2.0), -(root + b) / a.scale(2.0)]
    } else {
        [far / a.scale(2.0), c.scale(2.0) / far]
    };
    if spans.iter().any(|s| !s.is_finite()) || spans[0].intersect(spans[1]).is_some() {
        return None;
    }
    if spans[1].lo() < spans[0].lo() {
        spans.swap(0, 1);
    }
    let inside = spans.into_iter().filter(|s| s.intersect(window).is_some());
    Some(
        inside
            .map(|span| Bracket {
                span,
                certainty: Certainty::Simple,
            })
            .collect(),
    )
}

/// The value at `x`, and the slope.
fn value_and_slope(equation: &[Interval], x: Interval) -> (Interval, Interval) {
    let (mut value, mut slope) = (Interval::ZERO, Interval::ZERO);
    for &c in equation.iter().rev() {
        slope = slope * x + value;
        value = value * x + c;
    }
    (value, slope)
}

/// The sign of the equation at `x`; `None` when it may be zero.
fn sign_at(equation: &[Interval], x: f64) -> Option<bool> {
    sign(value_and_slope(equation, Interval::point(x)).0)
}

fn sign(value: Interval) -> Option<bool> {
    (!value.contains_zero()).then_some(value.lo() > 0.0)
}

/// The Bernstein coefficients of the equation on `piece`.
fn bernstein(equation: &[Interval], piece: Interval) -> ([Interval; MAX_DEGREE + 1], usize) {
    let n = equation.len() - 1;
    let mut c = [Interval::ZERO; MAX_DEGREE + 1];
    c[..=n].copy_from_slice(equation);
    // About the start of the piece, the rounding there no larger than the
    // values are.
    let start = Interval::point(piece.lo());
    for from in 0..n {
        for k in (from..n).rev() {
            c[k] = c[k] + c[k + 1] * start;
        }
    }
    // In steps of its length, each over the binomial of its order.
    let length = Interval::point(piece.hi()) - start;
    let (mut power, mut binomial) = (Interval::point(1.0), 1.0);
    for (k, c) in c.iter_mut().enumerate().take(n + 1) {
        *c = *c * power / Interval::point(binomial);
        power = power * length;
        binomial = binomial * (n - k) as f64 / (k + 1) as f64;
    }
    // Sums of the table's columns.
    for from in 0..n {
        for k in (from + 1..=n).rev() {
            c[k] = c[k] + c[k - 1];
        }
    }
    (c, n)
}

/// The most changes of sign the coefficients allow, each unclear one
/// taking either sign.
fn most_changes(coefficients: &[Interval]) -> usize {
    // The most, ending below zero and above.
    let (mut below, mut above) = (Some(0_usize), Some(0_usize));
    for (k, &c) in coefficients.iter().enumerate() {
        let ends = |same: Option<usize>, other: Option<usize>| {
            if k == 0 {
                return Some(0);
            }
            same.max(other.map(|n| n + 1))
        };
        let next = (ends(below, above), ends(above, below));
        (below, above) = match sign(c) {
            None => next,
            Some(true) => (None, next.1),
            Some(false) => (next.0, None),
        };
    }
    below.max(above).unwrap_or(0)
}

#[cfg(test)]
#[path = "roots_tests.rs"]
mod tests;
