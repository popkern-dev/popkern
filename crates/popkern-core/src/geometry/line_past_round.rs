//! A line against a round section: a circle in its plane, a sphere, or a
//! cylinder seen along its axis.
//!
//! The line is read from the place it comes nearest the centre: the
//! crossings stand the same way either side of it
//! ([`popkern_math::roots::half_chord`]). How near it comes is a distance,
//! so whether it touches is asked of a tolerance as it is, at any size and
//! at any speed of the line.

use popkern_math::roots::half_chord;

use super::Vec3;

/// A line where it passes a centre.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinePastRound {
    /// The line's parameter where it is nearest the centre.
    pub nearest: f64,
    /// How far from the centre it is there.
    pub offset: f64,
    /// The length of one step of its parameter, across the section.
    speed: f64,
}

impl LinePastRound {
    /// The line `from_centre + t·direction`, its origin given from the
    /// centre. `None` for a line that does not move.
    pub fn centre(from_centre: Vec3, direction: Vec3) -> Option<Self> {
        let speed_sq = direction.dot(&direction);
        if !(speed_sq > 0.0 && speed_sq.is_finite()) {
            return None;
        }
        let nearest = -from_centre.dot(&direction) / speed_sq;
        Some(Self {
            nearest,
            offset: (from_centre + direction * nearest).length(),
            speed: speed_sq.sqrt(),
        })
    }

    /// The line past an axis along the unit `axis`, its origin given from a
    /// point of it. `None` for a line that runs along the axis, to rounding.
    pub fn axis(from_axis: Vec3, direction: Vec3, axis: Vec3) -> Option<Self> {
        let across = |v: Vec3| v - axis * v.dot(&axis);
        let step = across(direction);
        let moves = step.length() > 8.0 * f64::EPSILON * direction.length();
        moves.then(|| Self::centre(across(from_axis), step))?
    }

    /// Where the line enters and leaves the round of `radius`, in that
    /// order. `None` where it passes outside.
    pub fn crossings(&self, radius: f64) -> Option<[f64; 2]> {
        let half = half_chord(radius, self.offset)? / self.speed;
        Some([self.nearest - half, self.nearest + half])
    }

    /// The same, a line passing outside by no more than `outside` met where
    /// it comes nearest.
    pub fn crossings_within(&self, radius: f64, outside: f64) -> Option<[f64; 2]> {
        self.crossings(radius)
            .or_else(|| (self.offset - radius <= outside).then_some([self.nearest; 2]))
    }

    /// The places the line meets the round: the two crossings, or the one
    /// it comes nearest at where it passes less than `inside` within it or
    /// no more than `outside` clear of it.
    pub fn contacts(&self, radius: f64, inside: f64, outside: f64) -> Vec<f64> {
        let depth = radius - self.offset;
        if depth < -outside {
            Vec::new()
        } else if depth < inside {
            vec![self.nearest]
        } else {
            self.crossings(radius).map(Vec::from).unwrap_or_default()
        }
    }
}

#[cfg(test)]
#[path = "line_past_round_tests.rs"]
mod tests;
