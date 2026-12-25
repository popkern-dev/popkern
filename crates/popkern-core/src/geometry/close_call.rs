//! Close calls: a length, an angle or an area against a limit, where the
//! two may stand closer than the arithmetic tells.
//!
//! The contract, a ladder ([`CloseCallRung`]). A question starts at the
//! rung that suits what it is asked of:
//!
//! 1. **Plain.** Ordinary floats, with a bound on their rounding made from
//!    the sizes of the terms. An answer past the bound is right. Nearly
//!    every question ends here, and leaves no record.
//! 2. **Exact.** The same comparison with no rounding, for stored numbers
//!    (coordinates, a normal, a tolerance): ties are told too.
//! 3. **Enclosed.** For a value that already carries an error (a sine, a
//!    projection), where exact arithmetic has nothing exact to start from:
//!    the comparison in intervals, right wherever they stand apart.
//! 4. **Undecided** ([`UndecidedReason::WithinRounding`]): a number that is
//!    not finite, a limit at the end of the floats' range (under about
//!    1e-146), a direction of no length, or intervals that meet. The caller
//!    asks a stronger test, passes it on or declines, as for every
//!    [`Answer`]. A caller that acts only on a sure answer writes
//!    `== Answer::Known(true)`, and the audit table says why the other two
//!    answers may be one there.
//!
//! An exact answer is about the numbers as stored. Two readers cannot
//! disagree on it, but it does not say that the shape is as it was meant:
//! the tolerance says that.

use std::cmp::Ordering;

use popkern_math::PortableMath;
use popkern_math::close_call as math;
use popkern_math::interval::Interval;

use super::{Point3, Vec3};
use crate::answer::{Answer, UndecidedReason};
use crate::attempt::{Climb, is_forced};

crate::ladder! {
    /// How a close call is told.
    pub enum CloseCallRung: "close call", equal {
        /// In plain floats, past their rounding.
        Plain => "plain arithmetic",
        /// With no rounding.
        Exact => "exact arithmetic",
        /// In intervals.
        Enclosed => "interval arithmetic",
    }
}

const WITHIN: &str = "closer than its rounding";
const NO_NUMBER: &str = "past the range of the floats";

fn array(p: &Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn components(v: &Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// The answer about stored numbers: `plain`, or what `exact` tells.
/// `gap` is how far apart the two sides read.
#[inline]
fn stored(
    plain: Option<Ordering>,
    exact: impl Fn() -> Option<Ordering>,
    gap: impl Fn() -> f64,
) -> Answer<Ordering> {
    if let Some(order) = plain
        && !is_forced(CloseCallRung::Plain)
    {
        return Answer::Known(order);
    }
    climbed(plain, exact, gap)
}

#[cold]
fn climbed(
    plain: Option<Ordering>,
    exact: impl Fn() -> Option<Ordering>,
    gap: impl Fn() -> f64,
) -> Answer<Ordering> {
    let mut climb = Climb::new(&CloseCallRung::ALL);
    while let Some(rung) = climb.next_rung() {
        let told = match rung {
            CloseCallRung::Plain => plain.ok_or(WITHIN),
            CloseCallRung::Exact => exact().ok_or(NO_NUMBER),
            CloseCallRung::Enclosed => {
                climb.skipped("stored numbers are told exactly");
                continue;
            }
        };
        match told {
            Ok(order) => {
                climb.served();
                return Answer::Known(order);
            }
            Err(why) => climb.declined(why),
        }
    }
    Answer::Undecided(UndecidedReason::WithinRounding { gap: gap() })
}

/// The distance from `p` to `q` against `reach`.
#[inline]
pub fn distance_against(p: &Point3, q: &Point3, reach: f64) -> Answer<Ordering> {
    let (from, to) = (array(p), array(q));
    stored(
        math::distance_plainly(from, to, reach),
        || math::distance_exactly(from, to, reach),
        || p.distance_to(q) - reach,
    )
}

/// Whether `p` and `q` are less than `reach` apart.
#[inline]
pub fn closer_than(p: &Point3, q: &Point3, reach: f64) -> Answer<bool> {
    distance_against(p, q, reach).map(Ordering::is_lt)
}

/// How far `point` is from the plane through `origin` across the unit
/// `normal`, on either side, against `reach`.
#[inline]
pub fn plane_distance_against(
    point: &Point3,
    origin: &Point3,
    normal: &Vec3,
    reach: f64,
) -> Answer<Ordering> {
    let (at, from, across) = (array(point), array(origin), components(normal));
    stored(
        math::plane_distance_plainly(at, from, across, reach),
        || math::plane_distance_exactly(at, from, across, reach),
        || (*point - *origin).dot(normal).abs() - reach,
    )
}

/// Whether `point` is less than `reach` off the plane through `origin`
/// across the unit `normal`.
#[inline]
pub fn nearer_plane_than(
    point: &Point3,
    origin: &Point3,
    normal: &Vec3,
    reach: f64,
) -> Answer<bool> {
    plane_distance_against(point, origin, normal, reach).map(Ordering::is_lt)
}

/// The sine of the angle between two directions, of any length, against
/// `sine`. Undecided too where one has no length.
#[inline]
pub fn sine_against(a: &Vec3, b: &Vec3, sine: f64) -> Answer<Ordering> {
    let (from, to) = (components(a), components(b));
    stored(
        math::sine_plainly(from, to, sine),
        || math::sine_exactly(from, to, sine),
        || a.cross(b).length() / (a.length() * b.length()) - sine,
    )
}

/// Whether two directions, or one and the other's opposite, are less than
/// `sine` from parallel.
#[inline]
pub fn nearer_parallel_than(a: &Vec3, b: &Vec3, sine: f64) -> Answer<bool> {
    sine_against(a, b, sine).map(Ordering::is_lt)
}

/// The area of the polygon through `corners` against `least`.
pub fn polygon_area_against(corners: &[Point3], least: f64) -> Answer<Ordering> {
    let corners: Vec<[f64; 3]> = corners.iter().map(array).collect();
    stored(
        math::polygon_area_plainly(&corners, least),
        || math::polygon_area_exactly(&corners, least),
        // Told apart by neither, the area reads as the limit.
        || 0.0,
    )
}

/// The curve in which a plane cuts a cone, clear of the apex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConicKind {
    /// Closed round one half of the cone; a circle where the plane is
    /// square to the axis.
    Ellipse,
    /// The plane runs along a ruling.
    Parabola,
    /// The plane meets both halves.
    Hyperbola,
}

/// Which conic a plane cuts from a cone, by how far the plane is from
/// running along a ruling.
///
/// With `n` the plane's unit normal, `a` the cone's unit axis and `θ` its
/// half angle, the plane runs along a ruling where `|n · a| = sin θ`. The
/// measure is `4 cos²θ ((n · a)² − sin²θ)`, the discriminant of the
/// section's equation in the plane: within `band` of zero the section
/// counts as a parabola.
pub fn conic_kind(n: &Vec3, a: &Vec3, half_angle: f64, band: f64) -> Answer<ConicKind> {
    let (across, sin, cos) = (n.dot(a), half_angle.psin(), half_angle.pcos());
    let scale = 4.0 * cos * cos;
    let measure = scale * (across.abs() - sin) * (across.abs() + sin);
    // Of at most one each: a few units of rounding in `n · a` and in the
    // sine, times the slope of a square.
    let doubt = 64.0 * f64::EPSILON;
    let mut climb = Climb::new(&CloseCallRung::ALL);
    while let Some(rung) = climb.next_rung() {
        let told = match rung {
            CloseCallRung::Plain => {
                let told = kind_of(measure - doubt, measure + doubt, band);
                told.ok_or(WITHIN)
            }
            CloseCallRung::Exact => {
                climb.skipped("a sine is not a stored number");
                continue;
            }
            CloseCallRung::Enclosed => {
                let theta = Interval::point(half_angle);
                let (sin, cos) = (Interval::sin(theta), Interval::cos(theta));
                let across = n.dot_enclosed(a).abs();
                let measure = cos.sqr().scale(4.0) * ((across - sin) * (across + sin));
                kind_of(measure.lo(), measure.hi(), band).ok_or("the two sides meet")
            }
        };
        match told {
            Ok(kind) => {
                climb.served();
                return Answer::Known(kind);
            }
            Err(why) => climb.declined(why),
        }
    }
    let gap = measure.abs() - band;
    Answer::Undecided(UndecidedReason::WithinRounding { gap })
}

/// The kind every measure from `lo` to `hi` has.
fn kind_of(lo: f64, hi: f64, band: f64) -> Option<ConicKind> {
    if lo > band {
        Some(ConicKind::Ellipse)
    } else if hi < -band {
        Some(ConicKind::Hyperbola)
    } else if lo >= -band && hi <= band {
        Some(ConicKind::Parabola)
    } else {
        None
    }
}

#[cfg(test)]
#[path = "close_call_tests.rs"]
mod tests;
