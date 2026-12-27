//! What a follower is asked for: the equations its curve holds to, and
//! where it ends. One marcher follows every curve; its users differ in
//! these.

use super::marching_settle::settled;
use super::marching_span::{Heading, heading};
use super::marching_touch::{on_touch, touch_heading};
use super::{MarchSample, marching_newton::march_project_with_iters};
use crate::geometry::intersection::degeneracy::DegeneracyHandler;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};

/// The equations a followed curve holds to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Holds {
    /// The two surfaces cross along it.
    Crossing,
    /// They are tangent along it, their gap least (or most) across it and no
    /// more than `reach`.
    Touching {
        /// The widest gap that is still a touch.
        reach: f64,
    },
}

/// Where a follower stops, short of an edge or a dead end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Until {
    /// Back at its start.
    Round,
    /// At a place of the curve, or passing it this near.
    At {
        /// The place.
        place: Point3,
        /// How near passes it.
        within: f64,
    },
}

impl Until {
    /// The distance to where it stops, which sets how long steps may be.
    pub(super) fn farthest(self, from: &Point3) -> f64 {
        match self {
            Self::Round => f64::INFINITY,
            Self::At { place, within } => place.distance_to(from).max(within),
        }
    }

    /// Whether a follower at `here` has long gone past where it was to stop:
    /// farther from it than `SPARE` times where it started.
    pub(super) fn is_lost(self, start: &Point3, here: &Point3) -> bool {
        const SPARE: f64 = 16.0;
        match self {
            Self::Round => false,
            Self::At { place, .. } => place.distance_to(here) > SPARE * self.farthest(start),
        }
    }
}

/// One user's rules.
#[derive(Clone, Copy)]
pub(crate) struct Rules<'a> {
    /// The equations held to.
    pub(crate) holds: Holds,
    /// Where it stops.
    pub(crate) until: Until,
    /// What is done where a normal or the direction is lost.
    pub(crate) handler: &'a dyn DegeneracyHandler,
}

impl<'a> Rules<'a> {
    /// A crossing followed until it closes: what the surface pairs ask.
    pub(crate) fn crossing(handler: &'a dyn DegeneracyHandler) -> Self {
        Self {
            holds: Holds::Crossing,
            until: Until::Round,
            handler,
        }
    }
}

impl Holds {
    /// The curve's heading at `sample`: a crossing's with the normals' cross
    /// product times `sign`, a touch's toward `along` where that is given.
    pub(crate) fn heading(
        self,
        surfaces: (&SurfaceGeometry, &SurfaceGeometry),
        sample: &MarchSample,
        (sign, along): (f64, Option<&Vec3>),
    ) -> Option<Heading> {
        match self {
            Self::Crossing => heading(surfaces, sample, sign),
            Self::Touching { .. } => touch_heading(surfaces, sample, (sign, along)),
        }
    }

    /// The curve's point in the plane through `target` across `along`,
    /// solved from `from`.
    pub(crate) fn solve(
        self,
        (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
        from: &MarchSample,
        (target, along): (&Point3, &Vec3),
        tolerance: &crate::tolerance::Tolerance,
    ) -> Option<MarchSample> {
        let linear = tolerance.linear();
        match self {
            Self::Crossing => {
                let (sample, _) = march_project_with_iters(
                    s1, from.u1, from.v1, s2, from.u2, from.v2, target, along, tolerance,
                )?;
                Some(settled((s1, s2), sample, along, linear))
            }
            Self::Touching { reach } => on_touch((s1, s2), from, (target, along), (linear, reach)),
        }
    }
}
