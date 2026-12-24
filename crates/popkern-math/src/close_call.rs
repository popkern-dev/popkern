//! A length or an angle against a limit, answered for the numbers as they
//! are stored.
//!
//! Each question comes in two forms.
//!
//! - `.._plainly` works it out in plain floats beside a bound on how far
//!   those can be off, and tells only where the two sides stand further
//!   apart than it. The bound is made from the sizes of the terms, not of
//!   the answer: a small difference of large numbers has the rounding of
//!   the large ones.
//! - `.._exactly` works the same formula out with no rounding ([`Exact`]).
//!   It always tells, ties too, but for a number that is not finite or a
//!   limit near the end of the floats' range (a length under about 1e-146).
//!
//! Which is asked when is the caller's: popkern-core's close-call ladder.
//!
//! An exact answer is about the stored numbers. They were rounded when
//! they were made, so it says that two readers cannot disagree, not that
//! the shape is as it was meant. The tolerance says that.

use std::cmp::Ordering;

use crate::exact::Exact;

/// The rounding of one operation, at most.
const STEP: f64 = 0.5 * f64::EPSILON;

/// A difference the plain floats can tell from zero.
///
/// `doubt` bounds the rounding of `value` less `limit`. The least it
/// counts for covers products too small for their rounding to be
/// relative.
#[inline]
fn plain(value: f64, limit: f64, doubt: f64) -> Option<Ordering> {
    let doubt = doubt + 1e-290;
    if value > limit + doubt {
        Some(Ordering::Greater)
    } else if value < limit - doubt {
        Some(Ordering::Less)
    } else {
        None
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn exact_dot(a: &[Exact; 3], b: &[Exact; 3]) -> Exact {
    let term = |k: usize| a[k].clone() * b[k].clone();
    term(0) + term(1) + term(2)
}

/// The distance from `p` to `q` against `reach`, in plain floats.
#[inline]
pub fn distance_plainly(p: [f64; 3], q: [f64; 3], reach: f64) -> Option<Ordering> {
    let between = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    let (value, limit) = (dot(between, between), reach * reach);
    // Every term is positive: the rounding is a part of the sum.
    let doubt = 8.0 * STEP * (value + limit);
    // The square of a reach below zero says nothing.
    plain(value, limit, doubt).filter(|_| reach >= 0.0)
}

/// The distance from `p` to `q` against `reach`, exactly.
#[cold]
pub fn distance_exactly(p: [f64; 3], q: [f64; 3], reach: f64) -> Option<Ordering> {
    let finite = p.iter().chain(&q).all(|x| x.is_finite());
    if finite && reach < 0.0 {
        return Some(Ordering::Greater);
    }
    if finite && reach == 0.0 {
        // No squares, so none too small to hold.
        return Some(if p == q {
            Ordering::Equal
        } else {
            Ordering::Greater
        });
    }
    let between = [0, 1, 2].map(|k| Exact::difference(p[k], q[k]));
    (exact_dot(&between, &between) - Exact::product(reach, reach)).sign()
}

/// The sine of the angle between two directions, of any length, against
/// `sine`, in plain floats.
#[inline]
pub fn sine_plainly(a: [f64; 3], b: [f64; 3], sine: f64) -> Option<Ordering> {
    let (mut value, mut doubt) = (0.0, 0.0);
    for (i, j) in [(1, 2), (2, 0), (0, 1)] {
        let (left, right) = (a[i] * b[j], a[j] * b[i]);
        let part = left - right;
        // Each product's rounding, and the difference's.
        let off = 2.0 * STEP * (left.abs() + right.abs());
        value += part * part;
        doubt += (2.0 * part.abs() + off) * off;
    }
    let limit = sine * sine * dot(a, a) * dot(b, b);
    let doubt = 1.01 * doubt + 16.0 * STEP * (value + limit);
    plain(value, limit, doubt).filter(|_| sine >= 0.0)
}

/// The sine of the angle between two directions, of any length, against
/// `sine`, exactly. `None` too where one has no direction.
#[cold]
pub fn sine_exactly(a: [f64; 3], b: [f64; 3], sine: f64) -> Option<Ordering> {
    if [a, b].iter().any(|v| v.iter().all(|x| *x == 0.0)) {
        return None;
    }
    let part = |i: usize, j: usize| Exact::product(a[i], b[j]) - Exact::product(a[j], b[i]);
    let cross = [part(1, 2), part(2, 0), part(0, 1)];
    let square = |v: [f64; 3]| {
        let v = v.map(Exact::new);
        exact_dot(&v, &v)
    };
    let limit = Exact::product(sine, sine) * square(a) * square(b);
    let told = (exact_dot(&cross, &cross) - limit).sign()?;
    Some(if sine < 0.0 { Ordering::Greater } else { told })
}

/// How far `point` is from the plane through `origin` across the unit
/// `normal`, either side, against `reach`, in plain floats.
#[inline]
pub fn plane_distance_plainly(
    point: [f64; 3],
    origin: [f64; 3],
    normal: [f64; 3],
    reach: f64,
) -> Option<Ordering> {
    let between = [0, 1, 2].map(|k| point[k] - origin[k]);
    let terms = [0, 1, 2].map(|k| between[k] * normal[k]);
    let size = terms[0].abs() + terms[1].abs() + terms[2].abs();
    let value = (terms[0] + terms[1] + terms[2]).abs();
    plain(value, reach, 5.0 * STEP * (size + reach.abs()))
}

/// How far `point` is from the plane through `origin` across the unit
/// `normal`, either side, against `reach`, exactly.
#[cold]
pub fn plane_distance_exactly(
    point: [f64; 3],
    origin: [f64; 3],
    normal: [f64; 3],
    reach: f64,
) -> Option<Ordering> {
    let between = [0, 1, 2].map(|k| Exact::difference(point[k], origin[k]));
    let signed = exact_dot(&between, &normal.map(Exact::new));
    let height = match signed.sign()? {
        Ordering::Less => -signed,
        Ordering::Equal | Ordering::Greater => signed,
    };
    (height - Exact::new(reach)).sign()
}

/// The area of the polygon through `corners` against `least`, in plain
/// floats: half the length of the sum of each corner crossed with the next
/// (Newell's formula).
pub fn polygon_area_plainly(corners: &[[f64; 3]], least: f64) -> Option<Ordering> {
    let (mut twice, mut off) = ([0.0; 3], [0.0; 3]);
    let steps = corners.len() as f64 + 3.0;
    for (from, to) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        for k in 0..3 {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            let part = (from[i] - to[i]) * (from[j] + to[j]);
            twice[k] += part;
            // A term is rounded in its making and by every sum after it.
            off[k] += steps * STEP * part.abs();
        }
    }
    let (value, limit) = (dot(twice, twice), 4.0 * least * least);
    let doubt = [0, 1, 2]
        .map(|k| (2.0 * twice[k].abs() + off[k]) * off[k])
        .iter()
        .sum::<f64>();
    let doubt = 1.01 * doubt + 8.0 * STEP * (value + limit);
    plain(value, limit, doubt).filter(|_| least >= 0.0)
}

/// The area of the polygon through `corners` against `least`, exactly.
#[cold]
pub fn polygon_area_exactly(corners: &[[f64; 3]], least: f64) -> Option<Ordering> {
    let mut twice = [0, 1, 2].map(|_| Exact::new(0.0));
    for (from, to) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        for (k, sum) in twice.iter_mut().enumerate() {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            let part =
                Exact::difference(from[i], to[i]) * (Exact::new(from[j]) + Exact::new(to[j]));
            *sum = std::mem::replace(sum, Exact::new(0.0)) + part;
        }
    }
    let limit = Exact::product(least, least) * Exact::new(4.0);
    let told = (exact_dot(&twice, &twice) - limit).sign()?;
    Some(if least < 0.0 { Ordering::Greater } else { told })
}

#[cfg(test)]
#[path = "close_call_tests.rs"]
mod tests;
