//! Trims that leap round a chart at a singular row.
//!
//! Every longitude meets at a sphere's pole, so a trim may reach it at one
//! and the next leave it at another, and the two do not say which way round
//! the chart the loop goes on: the face's sense does. Taken the shorter way,
//! 357 degrees of a ball read as the other 3 in the STEP reader, in the
//! measures and in the boolean's face walk alike (PK-1470).

use super::descriptor::ChartDescriptor;
use super::ops::singular_point_near;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_math::PortableMath;

/// The least turn that is a leap, as a part of the period.
pub(crate) const LEAP: f64 = 1.0e-6;

/// Whether the chart points `a` and `b` image one singular row's point, the
/// row one along which u is free.
pub fn on_one_free_row(
    d: &ChartDescriptor,
    s: &SurfaceGeometry,
    a: (f64, f64),
    b: (f64, f64),
) -> bool {
    let row = |(u, v): (f64, f64)| {
        singular_point_near(d, &s.point_at(u, v), d.linear)
            .filter(|(_, collapses_u)| *collapses_u)
            .map(|(r, _)| r.point)
    };
    matches!((row(a), row(b)), (Some(p), Some(q)) if p.distance_to(&q) <= d.linear)
}

/// Whether a loop leaps from `end`, where one trim stops, to `start`, where
/// the next goes on: other than whole periods apart, on one singular row.
pub fn leaps(d: &ChartDescriptor, s: &SurfaceGeometry, end: (f64, f64), start: (f64, f64)) -> bool {
    let Some(period) = d.u.map(|c| c.period) else {
        return false;
    };
    let gap = start.0 - end.0;
    let off = gap - period * (gap / period).round();
    off.abs() > LEAP * period && on_one_free_row(d, s, end, start)
}

/// Twice the area the trims bound, positive anticlockwise.
fn twice_area<'a>(trims: impl Iterator<Item = &'a (f64, f64)> + Clone) -> f64 {
    let next = trims.clone().cycle().skip(1);
    trims.zip(next).map(|(a, b)| a.0 * b.1 - b.0 * a.1).sum()
}

/// Whether the trims run back along themselves and bound nothing: both sides
/// of a ball's seam at one longitude.
pub fn bounds_nothing(trims: &[Vec<(f64, f64)>]) -> bool {
    let next = trims.iter().flatten().cycle().skip(1);
    let around: f64 = trims
        .iter()
        .flatten()
        .zip(next)
        .map(|(a, b)| (a.0 - b.0).phypot(a.1 - b.1))
        .sum();
    twice_area(trims.iter().flatten()).abs() <= LEAP * around * around
}

/// Trims to move, as `(first, count, by)`: `count` of them from the `first`,
/// cyclically, by `by` along u.
pub type TrimShift = (usize, usize, f64);

/// The shift that stands a loop's sampled `trims` round the side of it the
/// face lies on, the `left` or the right, for a loop that runs from one
/// singular row to another and back. `None` for any other loop, and for one
/// that stands so already.
pub fn shift_to_side(
    d: &ChartDescriptor,
    s: &SurfaceGeometry,
    trims: &[Vec<(f64, f64)>],
    left: bool,
) -> Option<TrimShift> {
    let period = d.u?.period;
    let n = trims.len();
    let ends = |k: usize| Some((*trims[k].first()?, *trims[k].last()?));
    let at_row: Vec<usize> = (0..n)
        .filter(|&k| {
            ends((k + n - 1) % n)
                .zip(ends(k))
                .is_some_and(|((_, end), (start, _))| on_one_free_row(d, s, end, start))
        })
        .collect();
    let &[first, second] = at_row.as_slice() else {
        return None;
    };
    if on_one_free_row(d, s, ends(first)?.0, ends(second)?.0) {
        return None;
    }
    let area = twice_area(trims.iter().flatten());
    if !bounds_nothing(trims) && (area > 0.0) == left {
        return None;
    }
    // Moved a period, the way back sweeps a whole chart more: the way that
    // gives the loop the sense its face has.
    let count = n - (second - first);
    let moved = |by: f64| {
        let mut trims = trims.to_vec();
        for k in 0..count {
            for p in &mut trims[(second + k) % n] {
                p.0 += by;
            }
        }
        twice_area(trims.iter().flatten())
    };
    let by = [period, -period]
        .into_iter()
        .find(|&by| (moved(by) > 0.0) == left)?;
    Some((second, count, by))
}
