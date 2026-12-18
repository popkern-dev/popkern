//! Structured tolerance type for geometric comparisons.
//!
//! [`Tolerance`] encapsulates six precision thresholds with a strict ordering
//! invariant: `numerical_floor < solver < linear`. Fields are private; access
//! via getter methods. [`Default`] is the kernel's one resolution
//! ([`crate::resolution`]); the builders make the named local bands an
//! operation works in (listed by `structural_resolution_authority`).

use crate::geometry::Point3;
use serde::{Deserialize, Serialize};

/// Relative allowance for rounding when a distance is compared with the
/// linear tolerance ([`Tolerance::within_linear`]). A distance between
/// points carries the rounding of their coordinates, not of the
/// tolerance: four ulps of the size box's farthest coordinate
/// (`resolution::SIZE_BOX_HALF`) over the resolution, 4.4e-5 at 1e-8 m,
/// so a gap of one resolution set anywhere in the box is within it.
pub(crate) const LINEAR_ROUNDING: f64 =
    4.0 * f64::EPSILON * crate::resolution::SIZE_BOX_HALF / crate::resolution::LINEAR;

/// Tolerance values for geometric comparisons.
///
/// Six precision thresholds organised from tightest to loosest:
/// - `numerical_floor` (1e-14) -- near machine epsilon, for zero checks
/// - `solver` (1e-10) -- convergence criterion for iterative solvers
/// - `linear` (1e-6) -- physical distance tolerance (point coincidence)
/// - `angular` (1e-4) -- angle tolerance in radians
/// - `parametric_base` (1e-8) -- floor for parameter-space comparisons
/// - `approximation` (1e-5) -- display / tessellation adequacy
///
/// **Ordering invariant:** `numerical_floor < solver < linear`.
///
/// Fields are private. Use getter methods to read values, and builder
/// methods or factories to construct.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Tolerance {
    /// Near machine epsilon. Fixed at 1e-14 -- invariant under unit scaling.
    #[serde(default = "default_numerical_floor")]
    numerical_floor: f64,

    /// Solver convergence threshold. Default: 1e-10.
    #[serde(default = "default_solver")]
    solver: f64,

    /// Distance tolerance for point coincidence and edge length. Default: 1e-6.
    linear: f64,

    /// Angle tolerance in radians. Default: 1e-4.
    angular: f64,

    /// Base parametric tolerance (floor). Use `parametric_at()` for
    /// derivative-scaled comparisons. Default: 1e-8.
    #[serde(alias = "parametric")]
    parametric_base: f64,

    /// Display / tessellation adequacy threshold. Default: 1e-5.
    #[serde(default = "default_approximation")]
    approximation: f64,
}

fn default_numerical_floor() -> f64 {
    1e-14
}
fn default_solver() -> f64 {
    crate::resolution::linear() * 1e-4
}
fn default_approximation() -> f64 {
    1e-5
}

impl Default for Tolerance {
    fn default() -> Self {
        Self {
            numerical_floor: 1e-14,
            solver: crate::resolution::linear() * 1e-4,
            linear: crate::resolution::linear(),
            angular: 1e-4,
            parametric_base: 1e-8,
            approximation: 1e-5,
        }
    }
}

// ---------------------------------------------------------------------------
// Getters
// ---------------------------------------------------------------------------

impl Tolerance {
    /// Near-machine-epsilon floor for zero checks.
    pub fn numerical_floor(&self) -> f64 {
        self.numerical_floor
    }

    /// Solver convergence threshold.
    pub fn solver(&self) -> f64 {
        self.solver
    }

    /// Distance tolerance for point coincidence.
    pub fn linear(&self) -> f64 {
        self.linear
    }

    /// This tolerance with its linear value read in `surface`'s chart
    /// units, for a solve working in uv (crossings of uv curves): on a
    /// chart whose parameters are dimensionless (angles, knot values) the
    /// linear value over the tuned scale, so the solve keeps the uv
    /// accuracy it was tuned at whatever the scale; on a chart with a
    /// length parameter, unchanged (`crate::resolution::in_chart_units`).
    pub fn in_chart_units(&self, surface: &crate::geometry::surface::SurfaceGeometry) -> Self {
        let linear = crate::resolution::in_chart_units(self.linear, surface);
        Self { linear, ..*self }
    }

    /// The linear tolerance, at least `floor`: a length tuned at the
    /// resolution of its day, read at the tuned scale (`tuned_scale`;
    /// docs/architecture/fixed-resolution.md).
    pub fn linear_at_least(&self, floor: f64) -> f64 {
        self.linear.max(floor * crate::tuned_scale())
    }

    /// Whether `distance` is within the linear tolerance: at or under
    /// it, allowing its rounding (a relative 1e-6, so walls placed a
    /// tolerance apart, which measure some ulps of their coordinates
    /// over it, are within it). Every decision that two things are one place reads the
    /// tolerance this way, inclusively, so no stage absorbs what
    /// another keeps (PK-1131).
    pub fn within_linear(&self, distance: f64) -> bool {
        distance <= self.linear_reach()
    }

    /// The largest distance [`Self::within_linear`] accepts: the linear
    /// tolerance with its rounding allowance, for searches that take a
    /// reach rather than a predicate.
    pub fn linear_reach(&self) -> f64 {
        self.linear * (1.0 + LINEAR_ROUNDING)
    }

    /// The open band inside which a contact decided by DISTANCE is a
    /// tangent touch: shallower than the linear tolerance less a
    /// ten-thousandth of it, and past the roundoff of coordinates of
    /// magnitude `scale`. A contact typed exactly one tolerance deep is
    /// then a secant to every solver and weld alike, never a coin flip
    /// between them (PK-789, PK-887): the edge must clear both the
    /// arithmetic (58 − 57.999999 = 9.99999997e-7) and the geometry a
    /// prior operation built (a ring arc a union left 2.1e-11 short of
    /// its radius read the same cap as tangent).
    pub fn tangency_band(&self, scale: f64) -> f64 {
        self.linear * (1.0 - 1e-4) - 16.0 * f64::EPSILON * scale.abs()
    }

    /// Angle tolerance in radians.
    pub fn angular(&self) -> f64 {
        self.angular
    }

    /// Base parametric tolerance (floor). Prefer `parametric_at()` when
    /// derivative magnitude is available.
    pub fn parametric_base(&self) -> f64 {
        self.parametric_base
    }

    /// Display / tessellation adequacy threshold.
    pub fn approximation(&self) -> f64 {
        self.approximation
    }
}

// ---------------------------------------------------------------------------
// Builders (backwards-compatible + new)
// ---------------------------------------------------------------------------

impl Tolerance {
    /// Set linear tolerance.
    pub fn with_linear(mut self, linear: f64) -> Self {
        self.linear = linear;
        self
    }

    /// Set angular tolerance.
    pub fn with_angular(mut self, angular: f64) -> Self {
        self.angular = angular;
        self
    }

    /// Set parametric base tolerance.
    ///
    /// This replaces the old `with_parametric` name but the behaviour is
    /// identical -- sets the `parametric_base` field.
    pub fn with_parametric(mut self, parametric: f64) -> Self {
        self.parametric_base = parametric;
        self
    }

    /// Set solver convergence threshold.
    pub fn with_solver(mut self, solver: f64) -> Self {
        self.solver = solver;
        self
    }

    /// Set numerical floor.
    pub fn with_numerical_floor(mut self, floor: f64) -> Self {
        self.numerical_floor = floor;
        self
    }

    /// Set approximation (display/tessellation) threshold.
    pub fn with_approximation(mut self, approx: f64) -> Self {
        self.approximation = approx;
        self
    }
}

// ---------------------------------------------------------------------------
// Comparison methods
// ---------------------------------------------------------------------------

impl Tolerance {
    /// Returns true if `v` is effectively zero (below numerical floor).
    pub fn nearly_zero(&self, v: f64) -> bool {
        v.abs() < self.numerical_floor
    }

    /// Returns true if a solver residual indicates convergence.
    pub fn solver_converged(&self, residual: f64) -> bool {
        residual < self.solver
    }

    /// Returns true if two points are within linear tolerance.
    ///
    /// Uses [`crate::adaptive_precision::adaptive_dist_sq_lt`] so
    /// the decision is order-independent and deterministic at the
    /// edge of the tolerance envelope. Avoids the sqrt in
    /// [`Point3::distance_to`] by comparing squared distances.
    pub fn points_coincident(&self, a: &Point3, b: &Point3) -> bool {
        crate::adaptive_precision::adaptive_dist_sq_lt(
            (a.x, a.y, a.z),
            (b.x, b.y, b.z),
            self.linear * self.linear,
        )
    }

    /// Returns true if two angles (in radians) are within angular tolerance.
    pub fn angles_equal(&self, a: f64, b: f64) -> bool {
        (a - b).abs() < self.angular
    }

    /// Returns true if two distances are within linear tolerance.
    pub fn distances_equal(&self, d1: f64, d2: f64) -> bool {
        (d1 - d2).abs() < self.linear
    }

    /// Returns true if two parameter values are within parametric tolerance,
    /// scaled by derivative magnitude.
    pub fn params_equal_at(&self, t1: f64, t2: f64, deriv_mag: f64) -> bool {
        (t1 - t2).abs() < self.parametric_at(deriv_mag)
    }

    /// Returns true if two parameter values are within the base parametric
    /// tolerance.
    #[deprecated(note = "Use params_equal_at() with derivative magnitude, \
        or compare against parametric_base() directly")]
    pub fn params_equal(&self, t1: f64, t2: f64) -> bool {
        (t1 - t2).abs() < self.parametric_base
    }

    /// Returns true if an approximation error is adequate for display.
    pub fn approx_adequate(&self, error: f64) -> bool {
        error < self.approximation
    }
}

// ---------------------------------------------------------------------------
// Derivative-scaled parametric tolerance
// ---------------------------------------------------------------------------

impl Tolerance {
    /// Parametric tolerance scaled by local derivative magnitude.
    ///
    /// Returns `(linear / derivative_mag).max(parametric_base)`. When the
    /// derivative magnitude is degenerate (below `numerical_floor`), returns
    /// `parametric_base` directly.
    pub fn parametric_at(&self, derivative_mag: f64) -> f64 {
        if derivative_mag < self.numerical_floor {
            return self.parametric_base;
        }
        (self.linear / derivative_mag).max(self.parametric_base)
    }
}

// ---------------------------------------------------------------------------
// Factories
// ---------------------------------------------------------------------------

impl Tolerance {
    /// Scale distance-based precision values for unit conversion.
    ///
    /// Three fields are invariant under unit scaling:
    /// - `numerical_floor` -- property of IEEE 754, not model
    /// - `angular` -- radians are dimensionless
    /// - `parametric_base` -- parameter space is dimensionless
    pub fn scale(&self, factor: f64) -> Self {
        Self {
            numerical_floor: self.numerical_floor,
            solver: self.solver * factor,
            linear: self.linear * factor,
            angular: self.angular,
            parametric_base: self.parametric_base,
            approximation: self.approximation * factor,
        }
    }
}

#[cfg(test)]
#[path = "tolerance_tests.rs"]
mod tolerance_tests;
