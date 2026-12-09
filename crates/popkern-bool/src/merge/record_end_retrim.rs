//! A record's end moved along itself onto the vertex it ends at.
//!
//! The vertex table can place a record end's vertex a way along the
//! record from the end the clip found: a ball meeting a block's wall
//! and its domed top ends its record on the wall at the wall's
//! tolerant edge, whose curve lies 5e-4 off the dome, while the vertex
//! sits where the ball, the wall and the dome meet, on the record's
//! own circle 4.6e-4 further on. Record insertion moved such an end by
//! dragging the end control point onto the node, which bends the last
//! span off both surfaces by up to the distance moved (a 6.2e-5 edge
//! off its sphere, declined by validation). Where the node lies on the
//! record, or on its end span's continuation, the end moves along the
//! record instead: a split at the node's foot when it lies within the
//! curve, else the end span continued to it
//! (`NurbsCurve::extended_to`, exact for a conic).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval, closest_point_in_window};
use popkern_core::geometry::nurbs_curve::NurbsCurve;

/// `curve` with its start (`at_start`) or end moved along itself to
/// `node`'s foot, when that foot, on the curve or its end span's
/// continuation, lies within `reach` of `node` and leaves the curve
/// longer than `reach`; `None` otherwise (the caller drags the end).
pub(crate) fn retrim_end(
    curve: &NurbsCurve,
    at_start: bool,
    node: Point3,
    reach: f64,
) -> Option<NurbsCurve> {
    let (t0, t1) = curve.parameter_range();
    let te = if at_start { t0 } else { t1 };
    let gap = curve.point_at(te).distance_to(&node);
    let speed = curve.derivative_at(te, 1).length();
    if !(speed > 0.0 && gap.is_finite()) {
        return None;
    }
    // The foot within twice the gap's parameter length of the end,
    // either way, the curve continued that far past it.
    let dt = (2.0 * gap / speed).min(t1 - t0);
    let longer = curve
        .extended_to(if at_start { t0 - dt } else { t1 + dt })
        .ok()?;
    let (lo, hi) = if at_start {
        (t0 - dt, (t0 + dt).min(t1))
    } else {
        ((t1 - dt).max(t0), t1 + dt)
    };
    let foot = closest_point_in_window(&longer, &node, lo, hi);
    if longer.point_at(foot).distance_to(&node) > reach {
        return None;
    }
    let other = if at_start { t1 } else { t0 };
    if longer.point_at(foot).distance_to(&longer.point_at(other)) <= reach {
        return None;
    }
    let (lo_all, hi_all) = longer.parameter_range();
    if foot <= lo_all || foot >= hi_all {
        // The foot at the continued curve's own end.
        return Some(longer);
    }
    let (left, right) = longer.split_at(foot).ok()?;
    Some(if at_start { right } else { left })
}

#[cfg(test)]
#[path = "record_end_retrim_tests.rs"]
mod tests;
