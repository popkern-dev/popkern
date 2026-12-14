//! The clamped form of a curve whose knots run past its range.

use super::NurbsCurve;
use crate::error::CoreError;
use crate::geometry::curve::CurveEval;

impl NurbsCurve {
    /// The same curve with its ends clamped: the first and last control
    /// points are its ends, as splicing needs. A periodic-form curve
    /// (uniform knots past both ends of its range) gets knots inserted
    /// at its ends until they clamp, and the control points past them
    /// dropped. Exact: parameters and points are unchanged.
    ///
    /// # Errors
    ///
    /// [`CoreError`] when a knot cannot be inserted.
    pub fn clamped(&self) -> Result<NurbsCurve, CoreError> {
        let (t0, t1) = self.parameter_range();
        let p = self.degree;
        let clamped_at = |t: f64| self.knots.iter().filter(|k| **k == t).count() > p;
        if clamped_at(t0) && clamped_at(t1) {
            return Ok(self.clone());
        }
        let mut curve = self.clone();
        for t in [t0, t1] {
            let held = curve.knots.iter().filter(|k| **k == t).count();
            curve = curve.insert_knots(&vec![t; p.saturating_sub(held)])?;
        }
        // With an end's knot held p times, the curve passes through the
        // control point those knots share.
        let count = |t: f64| curve.knots.partition_point(|k| *k <= t);
        let last_start = count(t0) - 1;
        let first_end = curve.knots.partition_point(|k| *k < t1);
        let (from, to) = (last_start.saturating_sub(p), first_end);
        let (Some(points), Some(weights), Some(inner)) = (
            curve.control_points.get(from..to),
            curve.weights.get(from..to),
            curve.knots.get(from + 1..first_end + p),
        ) else {
            return Err(CoreError::PreconditionFailed(
                "clamped: the knots do not cover the curve's range".into(),
            ));
        };
        let mut knots = Vec::with_capacity(inner.len() + 2);
        knots.push(t0);
        knots.extend_from_slice(inner);
        knots.push(t1);
        Ok(NurbsCurve {
            degree: p,
            knots,
            control_points: points.to_vec(),
            weights: weights.to_vec(),
        })
    }
}

#[cfg(test)]
#[path = "clamped_tests.rs"]
mod tests;
