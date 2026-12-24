//! Where a line meets a circle, and where two circles meet.
//!
//! Written about the middle of the chord, the quadratic has no middle
//! term: its two roots stand `√(r² − h²)` either side. Worked out as
//! `(r − h)(r + h)` that keeps its digits however close the line is to a
//! touch, where a discriminant made of squares keeps none. Whether two
//! crossings that close are a touch is the caller's to say, by distance.

/// Half the chord a circle of `radius` cuts from a line `offset` from its
/// centre. `None` where the line passes outside.
pub fn half_chord(radius: f64, offset: f64) -> Option<f64> {
    let (radius, offset) = (radius.abs(), offset.abs());
    (offset <= radius).then(|| ((radius - offset) * (radius + offset)).sqrt())
}

/// As [`half_chord`], for a line the caller knows to reach the circle: one
/// that passes outside does so by rounding or within a tolerance, and
/// touches it.
pub fn half_chord_or_touch(radius: f64, offset: f64) -> f64 {
    let (radius, offset) = (radius.abs(), offset.abs());
    ((radius - offset).max(0.0) * (radius + offset)).sqrt()
}

/// Where two circles meet, seen from the first one's centre.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CirclesMeet {
    /// How far the chord they share is, toward the second centre.
    pub along: f64,
    /// Half its length.
    pub half: f64,
}

/// Where two circles meet, their centres `apart`. `None` where they do
/// not, or have one centre.
pub fn circles_meet(apart: f64, first: f64, second: f64) -> Option<CirclesMeet> {
    let (sum, difference) = (first + second, first - second);
    let factors = [
        sum - apart,
        sum + apart,
        apart - difference,
        apart + difference,
    ];
    (apart > 0.0 && factors.iter().all(|f| *f >= 0.0)).then(|| CirclesMeet {
        along: 0.5 * (apart + difference * (sum / apart)),
        half: (factors[0] * factors[1]).sqrt() * (factors[2] * factors[3]).sqrt() / (2.0 * apart),
    })
}

#[cfg(test)]
#[path = "roots_round_tests.rs"]
mod tests;
