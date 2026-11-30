//! A clamped curve continued past an end by its own end span.
//!
//! A record ending at a vertex a short way along its own intersection
//! (the vertex table's anchor past the clip's crossing) must move its
//! end along itself: dragging the end control point bends the last span
//! off both surfaces by the distance moved. The end span is one
//! rational Bézier segment, a polynomial in homogeneous coordinates, and
//! continuing that polynomial is exact for a conic (a circle stays on
//! its circle) and agrees with a fitted span to its own order near the
//! end.

use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::curve::CurveEval;
use crate::geometry::nurbs_curve::NurbsCurve;

impl NurbsCurve {
    /// The curve continued to `t`, past either end of its parameter
    /// range, by its end span's own polynomial; parameters within the
    /// range are unchanged, and the result's range runs to `t`.
    ///
    /// # Errors
    ///
    /// [`CoreError::PreconditionFailed`] when the knot vector is not
    /// clamped at that end, `t` lies within the range, or a continued
    /// weight is not positive (a span continued too far).
    pub fn extended_to(&self, t: f64) -> Result<NurbsCurve, CoreError> {
        let (t_min, t_max) = self.parameter_range();
        if t > t_max {
            return self.extended_end(t);
        }
        if t < t_min {
            // Mirror, continue the end, mirror back; the mirror maps
            // s to t_min + T - s over the continued range [t_min, T].
            let far = t_min + t_max - t;
            let back = mirrored(&mirrored(self).extended_end(far)?);
            let shift = t - t_min;
            return Ok(NurbsCurve {
                knots: back.knots.iter().map(|k| k + shift).collect(),
                ..back
            });
        }
        Err(CoreError::PreconditionFailed(format!(
            "continuation to {t} lies within the range [{t_min}, {t_max}]"
        )))
    }

    fn extended_end(&self, t: f64) -> Result<NurbsCurve, CoreError> {
        let p = self.degree;
        let n = self.control_points.len();
        let (_, t_max) = self.parameter_range();
        let clamped =
            n > p && self.knots.len() == n + p + 1 && self.knots[n..].iter().all(|&k| k == t_max);
        if !clamped || p == 0 {
            return Err(CoreError::PreconditionFailed(
                "a continued end must be clamped".into(),
            ));
        }
        // The end span as a Bézier segment: its start knot `a` raised
        // to multiplicity p.
        let a = self.knots[n - 1];
        let mut curve = self.clone();
        let have = curve.knots.iter().filter(|&&k| k == a).count();
        if a < t_max {
            for _ in have..p {
                curve = curve.insert_knot(a)?;
            }
        }
        let m = curve.control_points.len();
        let homogeneous: Vec<[f64; 4]> = (m - p - 1..m)
            .map(|i| {
                let (q, w) = (curve.control_points[i], curve.weights[i]);
                [q.x * w, q.y * w, q.z * w, w]
            })
            .collect();
        // De Casteljau at s past 1: the left points are the segment
        // over [0, s], the original one continued.
        let s = (t - a) / (t_max - a);
        let mut level = homogeneous;
        let mut left = vec![level[0]];
        for _ in 0..p {
            level = level
                .windows(2)
                .map(|w| std::array::from_fn(|c| (1.0 - s) * w[0][c] + s * w[1][c]))
                .collect();
            left.push(level[0]);
        }
        for (k, h) in left.iter().enumerate() {
            if h[3].is_nan() || h[3] <= 0.0 {
                return Err(CoreError::PreconditionFailed(format!(
                    "continued weight {} not positive",
                    h[3]
                )));
            }
            let i = m - p - 1 + k;
            curve.control_points[i] = Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
            curve.weights[i] = h[3];
        }
        let len = curve.knots.len();
        for k in &mut curve.knots[len - p - 1..] {
            *k = t;
        }
        Ok(curve)
    }
}

/// The curve run backwards over the same range: `s` maps to
/// `t_min + t_max - s`.
fn mirrored(c: &NurbsCurve) -> NurbsCurve {
    let (t_min, t_max) = c.parameter_range();
    let mut knots: Vec<f64> = c.knots.iter().rev().map(|&k| t_min + t_max - k).collect();
    knots.sort_by(f64::total_cmp);
    NurbsCurve {
        degree: c.degree,
        knots,
        control_points: c.control_points.iter().rev().copied().collect(),
        weights: c.weights.iter().rev().copied().collect(),
    }
}

#[cfg(test)]
#[path = "extend_tests.rs"]
mod tests;
