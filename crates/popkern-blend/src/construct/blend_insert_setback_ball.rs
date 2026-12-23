//! The setback rung's rolling-ball step (PK-864): where the rounds can
//! carry the ball, the corner is carved and the carved region takes the
//! sphere directly, instead of fitting and certifying a KP20 cap that
//! the rolling-ball replacement would throw away (12.9 s of a rounded
//! tetrahedron's 13 s). Any refusal leaves the model as it was and the
//! corner continues down the rung as before.

use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::topology::BRep;

use super::{SetbackRung, commit};
use crate::construct::rolling_ball_opening_fill::{Piece, fill_opening};
use crate::construct::setback_decline::SetbackCapStrategy;
use crate::rolling_ball_opening::CornerOpening;
use crate::types::{ContinuityLevel, CornerMethod};

impl SetbackRung<'_> {
    /// The rolling ball, or why the corner has none (the model as it
    /// was): the ball of three rounds, or the opening of any number.
    ///
    /// Asked for, it runs first, without the KP20 cap it would replace
    /// (PK-864). Under a tangent `Auto` request it runs ahead of the
    /// fitted caps, once the KP20 cap has declined or bends past the
    /// fairness bound (PK-1395): the ball's curvature is 1 / r
    /// throughout, so by the ladder's own measure no fit is fairer, and it
    /// cuts each round back no further than the ball's own section: the
    /// bridged fit that served a pyramid's oblique base corners cut them
    /// back 5.1 where the ball needs 2.1 (r 1) and left the solid 7% short
    /// of the rounded one.
    pub(super) fn rolling_ball(
        &self,
        brep: &mut BRep,
    ) -> Result<super::InsertVertexBlendOutput, String> {
        if self.fillet_surfaces_pre.len() > 3 {
            return self.opening(brep);
        }
        let carried = crate::rolling_ball_corner::rounds_carry_a_ball(
            self.fillet_surfaces_pre.iter().map(|f| &f.surface),
            self.tolerance.linear_at_least(1e-9),
        );
        if !carried {
            return Err("the rounds carry no ball".to_string());
        }
        // The ring carve cuts where the crossing carve finds no strip
        // boundary to split.
        match self.ball(brep) {
            Ok(served) => Ok(served),
            Err(_) => self.opening(brep),
        }
    }

    /// The rolling ball over four or more rounds (PK-1395): one sphere
    /// where a ball touches every face, else the balls at rest and the
    /// cylinders between them; its reason (the model restored) when the corner
    /// holds no such opening or the carve refuses.
    fn opening(&self, brep: &mut BRep) -> Result<super::InsertVertexBlendOutput, String> {
        let tol = self.tolerance.linear_at_least(1e-9);
        let served = CornerOpening::of(self.fillet_surfaces_pre, tol).and_then(|opening| {
            let pieces = fill_opening(
                brep,
                self.vertex,
                &opening,
                self.fillet_surfaces_pre,
                self.tolerance,
            )?;
            brep.validate().map_err(|e| e.to_string())?;
            Ok((opening.radius, pieces))
        });
        let (radius, pieces) = match served {
            Ok(served) => served,
            Err(why) => {
                *brep = self.commit_snapshot.clone();
                return Err(why);
            }
        };
        let infos = pieces
            .into_iter()
            .map(|piece| {
                let (face, method, sphere) = match piece {
                    Piece::Ball(f, c) => (f, CornerMethod::RollingBallSphere, Some((c, radius))),
                    Piece::Ridge(f) => (f, CornerMethod::RollingBallRidge, None),
                };
                let mut info = self.info(face, method, ContinuityLevel::G1, None);
                info.setback_cap = false;
                info.cap_sphere = sphere;
                info
            })
            .collect();
        Ok((infos, None, Vec::new()))
    }

    /// The rolling-ball cap, or why the carve or the ball check refuses
    /// (the model restored).
    fn ball(&self, brep: &mut BRep) -> Result<super::InsertVertexBlendOutput, String> {
        let outcome = self
            .surgery(brep, SetbackCapStrategy::RollingBall)
            .map_err(|d| d.reason)?;
        let mut served = commit(brep, &self.commit_snapshot, &outcome, |f, _| {
            self.info(
                f,
                CornerMethod::RollingBallSphere,
                ContinuityLevel::G1,
                None,
            )
        })?;
        for info in &mut served.0 {
            info.setback_cap = false;
            if let Some(SurfaceGeometry::Sphere { center, radius, .. }) = brep
                .faces
                .get(info.face)
                .and_then(|f| f.surface.as_ref())
                .map(|s| &s.geometry)
            {
                info.cap_sphere = Some((*center, *radius));
            }
        }
        Ok(served)
    }
}
