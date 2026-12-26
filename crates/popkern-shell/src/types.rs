//! Public types for shell/offset operations.

use crate::error::ShellWarning;
use popkern_core::topology::BRep;

/// Direction for the shell offset.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShellDirection {
    /// Offset the inner skin inward (material is added outward).
    Inward,
    /// Offset the inner skin outward (material is removed inward).
    Outward,
    /// Split the thickness equally: half inward, half outward.
    Midplane,
}

/// Which side of a body's faces a thicken builds its wall on, relative
/// to their normals (a sheet made from a solid's faces keeps the
/// solid's outward normals).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ThickenSide {
    /// Half the thickness to each side.
    #[default]
    Both,
    /// The whole thickness along the normals.
    Outward,
    /// The whole thickness against the normals.
    Inward,
}

impl ThickenSide {
    /// The distances the outer (along the normals) and inner skins
    /// move for a wall `thickness` thick.
    pub fn distances(self, thickness: f64) -> (f64, f64) {
        match self {
            ThickenSide::Both => (thickness / 2.0, thickness / 2.0),
            ThickenSide::Outward => (thickness, 0.0),
            ThickenSide::Inward => (0.0, thickness),
        }
    }

    /// The side and thickness of the same wall asked for with a thickness
    /// that is not negative: a negative one builds on the other side.
    #[must_use]
    pub fn facing(self, thickness: f64) -> (Self, f64) {
        if thickness < 0.0 {
            let other = match self {
                ThickenSide::Both => ThickenSide::Both,
                ThickenSide::Outward => ThickenSide::Inward,
                ThickenSide::Inward => ThickenSide::Outward,
            };
            (other, -thickness)
        } else {
            (self, thickness)
        }
    }

    /// The shell direction the maximum-thickness check reads.
    pub fn direction(self) -> ShellDirection {
        match self {
            ThickenSide::Both => ShellDirection::Midplane,
            ThickenSide::Outward => ShellDirection::Outward,
            ThickenSide::Inward => ShellDirection::Inward,
        }
    }
}

/// How gap edges — edges whose adjacent offset surfaces separate over
/// their natural windows (convex w.r.t. the displacement direction) —
/// are closed (design §5 Stage 3, PK-325).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum JoinStyle {
    /// Rolling-ball fills: cylinder/torus/canal windows along gap edges,
    /// sphere windows at gap corners. The Minkowski-faithful result — the
    /// shape the SDF offset definition `dist(p, S) ≤ d` describes.
    #[default]
    Arc,
    /// Extend the adjacent offset surfaces and intersect; the sharp
    /// result. Declines per-edge with [`crate::error::ShellError::JoinFailed`]
    /// (naming the arc join as the working alternative) where the
    /// extensions do not meet.
    Intersection,
}

/// How regions of the offset skin that globally self-intersect —
/// distinct surface regions offset onto colliding positions (thin
/// walls, spindled tori) — are handled (design §5 Stage 4, PK-327).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TrimPolicy {
    /// Detect the colliding regions, remove the unrealized material
    /// (points that do not achieve their own offset distance against
    /// the source body), and re-close the skin along the exact
    /// self-intersection curves. The Minkowski-faithful result.
    #[default]
    Trim,
    /// Decline with [`crate::error::ShellError::SelfIntersecting`]
    /// carrying the detected region reports instead of trimming.
    Decline,
}

/// Options controlling shell operation behavior.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ShellOptions {
    /// When true, faces that fail to offset are auto-removed with a warning
    /// instead of causing the entire operation to fail.
    pub allow_partial: bool,
    /// How gap edges are closed. Defaults to [`JoinStyle::Arc`]
    /// (Minkowski-faithful). Skins whose gap corners reach a vertex
    /// class the arc machinery does not yet serve (mixed
    /// convex/concave corners, rim vertices — PK-326) downgrade to
    /// [`JoinStyle::Intersection`] with a
    /// [`crate::error::ShellWarning::JoinStyleDowngraded`] warning.
    pub join_style: JoinStyle,
    /// How globally self-intersecting offset regions are handled.
    /// Defaults to [`TrimPolicy::Trim`] (Minkowski-faithful).
    pub trim_policy: TrimPolicy,
    /// What a shell whose result touches itself does (a wall closed
    /// exactly): [`popkern_bool::NonManifoldPolicy::General`] serves
    /// one general body glued along the contact; otherwise it declines
    /// [`crate::error::ShellError::SelfContact`] (the default; a solid
    /// touching itself has no separate bodies to split into).
    pub non_manifold: popkern_bool::NonManifoldPolicy,
}

impl Default for ShellOptions {
    fn default() -> Self {
        Self {
            allow_partial: true,
            join_style: JoinStyle::default(),
            trim_policy: TrimPolicy::default(),
            non_manifold: popkern_bool::NonManifoldPolicy::Decline,
        }
    }
}

impl ShellOptions {
    /// Builder: set the gap-edge join style (`#[non_exhaustive]` blocks
    /// cross-crate struct literals; downstream callers chain from
    /// [`ShellOptions::default`]).
    #[must_use]
    pub fn with_join_style(mut self, join_style: JoinStyle) -> Self {
        self.join_style = join_style;
        self
    }

    /// Builder: set whether failing faces are auto-removed with a
    /// warning instead of failing the whole operation.
    #[must_use]
    pub fn with_allow_partial(mut self, allow_partial: bool) -> Self {
        self.allow_partial = allow_partial;
        self
    }

    /// Builder: set how globally self-intersecting offset regions are
    /// handled.
    #[must_use]
    pub fn with_trim_policy(mut self, trim_policy: TrimPolicy) -> Self {
        self.trim_policy = trim_policy;
        self
    }

    /// Builder: set what a result touching itself does.
    #[must_use]
    pub fn with_non_manifold(mut self, policy: popkern_bool::NonManifoldPolicy) -> Self {
        self.non_manifold = policy;
        self
    }
}

/// Result of a successful shell operation.
#[derive(Debug, Clone)]
pub struct ShellResult {
    /// The resulting BRep solid.
    pub brep: BRep,
    /// Any warnings generated during the operation.
    pub warnings: Vec<ShellWarning>,
}

/// The bodies the operation returns keep their check reports
/// (`popkern_core::kept_report!`, FD2 S3).
impl popkern_core::validation::report::CarriesBodies for ShellResult {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut popkern_core::topology::BRep)) {
        visit(&mut self.brep);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shell_direction_variants() {
        assert_eq!(ShellDirection::Inward, ShellDirection::Inward);
        assert_ne!(ShellDirection::Inward, ShellDirection::Outward);
        let _ = format!("{:?}", ShellDirection::Midplane);
    }

    #[test]
    fn shell_options_default_allows_partial() {
        let opts = ShellOptions::default();
        assert!(opts.allow_partial);
    }

    #[test]
    fn shell_result_debug() {
        let result = ShellResult {
            brep: BRep::new(),
            warnings: vec![],
        };
        let _ = format!("{:?}", result);
    }
}
