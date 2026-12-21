//! A sketch's lengths rescaled whole (a document saved before the kernel
//! held metres opens with its millimetre numbers scaled by 1e-3,
//! docs/architecture/fixed-resolution.md).
//!
//! Every parameter is a length except the angles (an arc's start and
//! end, a conic's rotation, a rigid set's turn); a constraint's value is
//! rescaled by its dimension (a distance by `k`, an end curvature by
//! `1/k`, an angle or a ratio kept). Dimension expressions cannot be
//! rescaled without their dimensions, so a sketch holding any declines.

use popkern_math::hash::FastHashSet as HashSet;

use crate::Sketch;
use crate::constraint::Constraint;
use crate::pattern::PatternKind;

/// Why a sketch's lengths could not be rescaled.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ScaleError {
    /// The sketch drives dimensions by expressions, whose literals carry
    /// no dimension to rescale by.
    #[error("the sketch drives {count} dimension(s) by expressions")]
    DimensionExpressions {
        /// How many constraints an expression drives.
        count: usize,
    },
}

/// How a constraint value of this kind rescales with lengths: by `k`
/// (a length), `1/k` (a curvature), or not at all.
fn value_power(c: &Constraint) -> i32 {
    match c {
        Constraint::Distance(..)
        | Constraint::PointLineDistance(..)
        | Constraint::FocalDistance(..)
        | Constraint::OffsetLine(..)
        | Constraint::OffsetArc(..)
        | Constraint::OrdinateX(..)
        | Constraint::OrdinateY(..)
        | Constraint::SplineLength(..) => 1,
        Constraint::SplineFixedEndCurvature(..) => -1,
        _ => 0,
    }
}

/// `c`'s value rescaled by lengths `k`.
fn scale_constraint(c: &mut Constraint, k: f64) {
    match c {
        Constraint::Distance(_, _, d)
        | Constraint::PointLineDistance(_, _, d)
        | Constraint::FocalDistance(_, d)
        | Constraint::OffsetLine(_, _, d)
        | Constraint::OffsetArc(_, _, d)
        | Constraint::OrdinateX(_, d)
        | Constraint::OrdinateY(_, d)
        | Constraint::SplineLength(_, d) => *d *= k,
        Constraint::SplineFixedEndCurvature(_, _, kappa) => *kappa /= k,
        Constraint::RelativePosition(_, _, dx, dy) => {
            *dx *= k;
            *dy *= k;
        }
        _ => {}
    }
}

impl Sketch {
    /// Rescale every length of the sketch by `k` (its geometry, its
    /// dimensions, its fixed positions, rigid sets, linear patterns and
    /// stored configurations), angles and ratios kept.
    ///
    /// # Errors
    ///
    /// [`ScaleError::DimensionExpressions`] when expressions drive
    /// dimensions; the sketch is unchanged.
    pub fn scale_lengths(&mut self, k: f64) -> Result<(), ScaleError> {
        if !self.expressions.is_empty() {
            return Err(ScaleError::DimensionExpressions {
                count: self.expressions.len(),
            });
        }
        let angles = self.angle_params();
        let scale_params = |params: &mut [f64]| {
            for (i, p) in params.iter_mut().enumerate() {
                if !angles.contains(&i) {
                    *p *= k;
                }
            }
        };
        scale_params(&mut self.params);
        // Fixed values follow their constraint's own layout: a conic's
        // last is its rotation, a spline end tangent is a direction.
        for entry in self.constraints.values_mut() {
            let keep_last = matches!(
                entry.constraint,
                Constraint::FixedEllipse(_)
                    | Constraint::FixedParabola(_)
                    | Constraint::FixedHyperbola(_)
            );
            let direction = matches!(entry.constraint, Constraint::SplineFixedEndTangent(..));
            let n = entry.fixed_values.len();
            if !direction {
                for (i, v) in entry.fixed_values.iter_mut().enumerate() {
                    if !(keep_last && i + 1 == n) {
                        *v *= k;
                    }
                }
            }
            scale_constraint(&mut entry.constraint, k);
        }
        for set in self.rigid_sets.values_mut() {
            for o in set
                .reference_offsets
                .iter_mut()
                .chain(set.center_ref_offsets.iter_mut())
            {
                o.0 *= k;
                o.1 *= k;
            }
            set.initial_centroid.0 *= k;
            set.initial_centroid.1 *= k;
        }
        for pattern in self.patterns.values_mut() {
            if let PatternKind::Linear { spacing, .. } = &mut pattern.kind {
                *spacing *= k;
            }
        }
        let powers: Vec<_> = self
            .constraints
            .iter()
            .map(|(h, e)| (h, value_power(&e.constraint)))
            .collect();
        for config in self.configs.values_mut() {
            for (h, snapshot) in config.constraint_states.iter_mut() {
                let power = powers.iter().find(|(c, _)| c == h).map_or(0, |p| p.1);
                if let Some(v) = snapshot.value.as_mut() {
                    *v *= k.powi(power);
                }
            }
            if let Some(params) = config.solved_params.as_mut() {
                for (i, p) in params.iter_mut().enumerate() {
                    if !angles.contains(&i) {
                        *p *= k;
                    }
                }
            }
        }
        Ok(())
    }

    /// The parameter indices that are angles.
    fn angle_params(&self) -> HashSet<usize> {
        let mut out = HashSet::default();
        for a in self.arcs.values() {
            let i = a.param_indices();
            out.insert(i[3]);
            out.insert(i[4]);
        }
        for e in self.ellipses.values() {
            out.insert(e.param_indices()[4]);
        }
        for p in self.parabolas.values() {
            out.insert(p.param_indices()[3]);
        }
        for h in self.hyperbolas.values() {
            out.insert(h.param_indices()[4]);
        }
        for r in self.rigid_sets.values() {
            out.insert(r.param_start + 2);
        }
        out
    }
}

#[cfg(test)]
#[path = "sketch_scale_tests.rs"]
mod tests;
