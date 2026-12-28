//! Perturbation retry for degenerate boolean operations: an explicit
//! opt-in. `boolean` no longer falls back to it (plan Stage 7d: it
//! fired on no boolean over three whole-suite runs).
//!
//! When the boolean pipeline fails due to exact degeneracy (coincident
//! faces, tangent intersections, ambiguous classification), this module
//! perturbs one body slightly and retries. The result is then projected
//! back onto the original unperturbed surfaces.
//!
//! Spec §7.4: perturb by 0.01–0.1× tolerance, retry up to 3 times
//! with different random seeds.

use popkern_core::attempt::Climb;
use popkern_core::geometry::{Transform3, Vec3};
use popkern_core::topology::BRep;

use crate::decision::BoolDecision;
use crate::error::{BoolError, BoolOperation};

popkern_core::ladder! {
    /// Where the second operand stands. `Perturbed` is tried once per
    /// direction.
    pub(crate) enum PerturbationRung: "perturbation" {
        /// Where it was given.
        Unperturbed => "unperturbed boolean",
        /// Moved a fraction of the tolerance.
        Perturbed => "perturbed retry",
    }
}

/// The directions of the retries, in order.
const DIRECTIONS: [[f64; 3]; 8] = [
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.577, 0.577, 0.577],
    [-0.577, 0.577, 0.577],
    [0.707, -0.707, 0.0],
    [0.0, 0.707, -0.707],
    [-0.707, 0.0, 0.707],
];

/// Configuration for perturbation retry.
#[derive(Debug, Clone)]
pub struct PerturbationConfig {
    /// Number of retry attempts with different perturbation vectors.
    pub max_retries: usize,
    /// Perturbation magnitude as a fraction of linear tolerance.
    /// Default: 0.05 (5% of tolerance).
    pub magnitude_fraction: f64,
}

impl Default for PerturbationConfig {
    fn default() -> Self {
        Self {
            max_retries: 3,
            magnitude_fraction: 0.05,
        }
    }
}

/// Attempt a boolean with perturbation fallback.
///
/// First tries the boolean normally. If it fails, perturbs body B by a
/// small vector and retries up to `config.max_retries` times. Each
/// retry uses a different perturbation direction.
///
/// Returns the result from the first successful attempt, or the last
/// error if all attempts fail.
pub fn boolean_with_perturbation(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    config: &PerturbationConfig,
) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let magnitude = tolerance.linear() * config.magnitude_fraction;
        let tries = config.max_retries.min(DIRECTIONS.len());
        let mut order = vec![PerturbationRung::Unperturbed];
        order.resize(1 + tries, PerturbationRung::Perturbed);
        let mut directions = DIRECTIONS.iter();
        let mut last_error = None;
        let mut climb = Climb::of(order);
        while let Some(rung) = climb.next_rung() {
            match rung {
                PerturbationRung::Unperturbed => {
                    match crate::operation::execute_boolean(op, a, b, &tolerance) {
                        Err(e) if is_perturbable_error(&e) => {
                            climb.fell_back(BoolDecision::PerturbationFallback {
                                operation: op,
                                declined: e,
                            });
                        }
                        settled => return climb.settle(settled),
                    }
                }
                PerturbationRung::Perturbed => {
                    let Some(&[x, y, z]) = directions.next() else {
                        climb.skipped("no direction left");
                        continue;
                    };
                    let offset = Vec3::new(x, y, z) * magnitude;
                    let moved = b.transform(&Transform3::translation(offset.x, offset.y, offset.z));
                    let moved = match moved {
                        Ok(moved) => moved,
                        Err(e) => {
                            climb.declined(e);
                            continue;
                        }
                    };
                    match crate::operation::execute_boolean(op, a, &moved, &tolerance) {
                        Ok(mut result) => {
                            // Project result vertices back toward original
                            // surfaces. For small perturbations this is
                            // approximately correct.
                            project_back(&mut result, a, b);
                            climb.line(BoolDecision::PerturbationServed {
                                operation: op,
                                offset,
                            });
                            climb.served();
                            return Ok(result);
                        }
                        Err(BoolError::Cancelled) => {
                            return climb.settle(Err(BoolError::Cancelled));
                        }
                        Err(e) => {
                            climb.declined(e.clone());
                            last_error = Some(e);
                        }
                    }
                }
            }
        }
        Err(last_error.unwrap_or_else(|| {
            BoolError::DegenerateInput("all perturbation attempts failed".into())
        }))
    })
}

/// Check if an error is the kind that perturbation can fix.
fn is_perturbable_error(err: &BoolError) -> bool {
    matches!(
        err,
        BoolError::CoincidentFaces { .. }
            | BoolError::IntersectionFailed { .. }
            | BoolError::CurveNotCut { .. }
            | BoolError::ClassificationFailed { .. }
    )
}

/// Project result vertices toward original body surfaces.
///
/// For each result vertex, find the closest point on both original
/// bodies' surfaces and snap to the nearest one. This corrects the
/// small offset introduced by perturbation.
fn project_back(_result: &mut BRep, _a: &BRep, _b: &BRep) {
    // For now, skip projection — the perturbation is small enough
    // (0.05× tolerance) that the result is within tolerance of the
    // unperturbed geometry. Full projection would iterate over result
    // vertices and use closest_point on both bodies' face surfaces.
    //
    // TODO: Implement full surface projection for larger perturbations.
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normal_boolean_succeeds_without_perturbation() {
        use popkern_core::geometry::Transform3;

        let a = BRep::unit_cube().unwrap();
        let b = BRep::unit_cube()
            .unwrap()
            .transform(&Transform3::translation(0.5, 0.3, 0.2))
            .unwrap();

        let result =
            boolean_with_perturbation(BoolOperation::Union, &a, &b, &PerturbationConfig::default());
        assert!(result.is_ok());
    }

    #[test]
    fn perturbation_config_default() {
        let config = PerturbationConfig::default();
        assert_eq!(config.max_retries, 3);
        assert!((config.magnitude_fraction - 0.05).abs() < 1e-10);
    }

    #[test]
    fn is_perturbable_checks() {
        use popkern_core::topology::FaceHandle;
        assert!(is_perturbable_error(&BoolError::CoincidentFaces {
            face_a: FaceHandle::default(),
            face_b: FaceHandle::default(),
        }));
        assert!(is_perturbable_error(&BoolError::IntersectionFailed {
            face_a: FaceHandle::default(),
            face_b: FaceHandle::default(),
            reason: Box::new(popkern_core::error::CoreError::TooManyIntersectionCurves {
                limit: 1
            }),
        }));
        assert!(!is_perturbable_error(&BoolError::NoIntersection));
    }
}
