//! Which way a march goes on from a sample, and how far it may at most.

use super::marching_helpers::{find_tangent_march_direction, recover_singular_normal};
use super::marching_rules::{Holds, Rules};
use super::marching_span::Heading;
use super::{MarchSample, SurfaceWindow};
use crate::geometry::Vec3;
use crate::geometry::curve_account::CurveStop;
use crate::geometry::intersection::touch_ring::window_extent;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// The faces' size over the longest step.
pub(super) const STEPS_ACROSS_FACES: f64 = 16.0;
/// The part of the faces' size of a step taken where the surfaces say no
/// way: 0.6 um over a face of 10 mm.
pub(super) const BLIND: f64 = 1.0 / 16384.0;
/// The part of the faces' size a step over a chart's singular row is.
pub(super) const OVER_A_ROW: f64 = 1.0 / 1024.0;

/// The size of the smaller of two faces over their windows, the size box's
/// where neither is bounded.
pub(super) fn faces_size(first: SurfaceWindow<'_>, second: SurfaceWindow<'_>) -> f64 {
    [first, second]
        .map(|(s, w)| window_extent(s, w))
        .into_iter()
        .filter(|x| x.is_finite() && *x > 0.0)
        .fold(2.0 * crate::resolution::size_box_half(), f64::min)
}

/// What says which way a march goes on.
pub(super) struct Ahead<'a> {
    pub(super) surfaces: (&'a SurfaceGeometry, &'a SurfaceGeometry),
    pub(super) rules: &'a Rules<'a>,
    pub(super) tolerance: &'a Tolerance,
    pub(super) sign: f64,
    pub(super) blind: f64,
}

impl Ahead<'_> {
    /// The unit direction from `at`, whose heading is `facing`, and the step
    /// to take along it, `step` where nothing there says less.
    pub(super) fn direction(
        &self,
        at: &MarchSample,
        facing: Option<Heading>,
        step: f64,
    ) -> Result<(Vec3, f64), CurveStop> {
        match self.rules.holds {
            Holds::Touching { .. } => {
                let along = facing.ok_or(CurveStop::NoDirection)?.along;
                Ok((along, step))
            }
            Holds::Crossing => self.across_normals(at, step),
        }
    }

    /// The direction square to both normals.
    fn across_normals(&self, at: &MarchSample, step: f64) -> Result<(Vec3, f64), CurveStop> {
        let epsilon = self.tolerance.solver();
        let (s1, s2) = self.surfaces;
        let (n1, step) = self.normal(s1, (at.u1, at.v1), at, step)?;
        let (n2, step) = self.normal(s2, (at.u2, at.v2), at, step)?;
        let along = n1.cross(&n2);
        // Tangent where the normals' angle has a near-zero sine. Chart
        // normals carry the charts' speeds: at a thousandth scale the
        // bare |N1 x N2| read 3e-13 at a 0.17 crossing and the march
        // stalled at the tolerance step (SW-E 765).
        if along.length() >= epsilon * n1.length() * n2.length() {
            // By its own length, which the test above holds from zero.
            let along = crate::resolution::normalized_at(along, 4).ok_or(CurveStop::NoDirection)?;
            return Ok((along * self.sign, step));
        }
        let handler = self.rules.handler;
        if handler.on_tangent_during_march(&at.point, n1.angle_to(&n2)) {
            return Err(CurveStop::NoDirection);
        }
        // Handler returned false (robust): the way the perturbed places say.
        let found = find_tangent_march_direction(
            s1,
            at.u1,
            at.v1,
            s2,
            at.u2,
            at.v2,
            &at.point,
            self.tolerance,
        );
        let along = found.ok_or(CurveStop::NoDirection)?;
        Ok((along * self.sign, self.blind))
    }

    /// The normal of `s` at `uv`, estimated beside it where it has none.
    fn normal(
        &self,
        s: &SurfaceGeometry,
        uv: (f64, f64),
        at: &MarchSample,
        step: f64,
    ) -> Result<(Vec3, f64), CurveStop> {
        let n = s.normal_at(uv.0, uv.1);
        // Chart normals are lengths squared (fixed-resolution.md S2).
        if n.length() >= self.tolerance.solver() * crate::tuned_scale() {
            return Ok((n, step));
        }
        if self.rules.handler.on_singularity(&at.point) {
            return Err(CurveStop::NoNormal);
        }
        recover_singular_normal(s, uv.0, uv.1, step, self.tolerance).ok_or(CurveStop::NoNormal)
    }
}
