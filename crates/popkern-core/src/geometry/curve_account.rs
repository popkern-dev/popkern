//! What an intersection curve says of itself: how sure it is, how it was
//! made, and how each end stopped.
//!
//! Every function that makes a [`CurveOnSurface`](super::curve_on_surface::CurveOnSurface)
//! gives one; the field has no default. A curve that could not go on names
//! the reason, so whoever reads it never takes a trace that gave out for one
//! that ended.

use super::certify::bound_curve_once;
use super::chart::ChartDescriptor;
use super::chart::ops::singular_point_near;
use super::curve::CurveEval;
use super::curve_on_surface::CurveOnSurface;
use super::surface::{SurfaceEval, SurfaceGeometry};
use super::surface_kind::SurfaceKind;
use crate::tolerance::Tolerance;
use serde::{Deserialize, Serialize};

/// How sure a curve is.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum CurveCertainty {
    /// The curve is the intersection, written down.
    Exact,
    /// Proved to lie within a bound of both surfaces.
    Certified {
        /// The bound.
        within: f64,
    },
    /// Fitted through points followed along the surfaces.
    Marched {
        /// The widest gap measured between the curve and its surfaces.
        error: f64,
    },
    /// Fitted through points each solved for on its own.
    Fitted {
        /// The widest gap measured between the curve and its surfaces.
        error: f64,
    },
}

impl CurveCertainty {
    /// How far the curve may stand off its surfaces: what was proved, or
    /// the widest gap measured (none for one not yet measured).
    pub fn gap(&self) -> f64 {
        match *self {
            Self::Exact => 0.0,
            Self::Certified { within } => within,
            Self::Marched { error } | Self::Fitted { error } => error.max(0.0),
        }
    }
}

/// The way a curve was made.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CurveMethod {
    /// A line, circle or ellipse worked out from the surfaces' numbers.
    Conic,
    /// A row or column of a spline surface.
    IsoCurve,
    /// One equation solved on each of a surface's lines or circles.
    SweptRoots,
    /// Followed step by step.
    March,
    /// An edge of one body, lying in a face of the other.
    EdgeInFace,
    /// The edge of an area two faces share.
    OverlapBoundary,
    /// Handed over by the caller, by no intersection.
    Given,
}

/// Why a followed curve could not go on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CurveStop {
    /// No step from its last point solved.
    NoStepSolves,
    /// It passed its start again and again without closing.
    Orbits,
    /// It turned round on itself.
    TurnsBack,
    /// Its steps went nowhere.
    NoProgress,
    /// It took every step it was allowed.
    StepBudget,
    /// A surface has no normal there.
    NoNormal,
    /// The surfaces are tangent there and no way on was found.
    NoDirection,
    /// The surfaces, tangent along it, part there.
    Parted,
}

/// How a curve's end stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CurveEnd {
    /// The curve is closed: it ends where it starts.
    Closed,
    /// At the edge of a surface or of the window asked for.
    SurfaceEdge,
    /// At a sphere's pole or a cone's tip.
    SingularPoint,
    /// At a place the surfaces are tangent, where branches meet.
    TangentPoint,
    /// Goes on in another curve: cut at a chart's seam or a crease.
    Continued,
    /// Cut here by whoever trimmed the curve to a face.
    Trimmed,
    /// Stopped for want of a way on.
    Stopped(CurveStop),
}

/// What a curve says of itself.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CurveAccount {
    /// How sure it is.
    pub certainty: CurveCertainty,
    /// How it was made.
    pub method: CurveMethod,
    /// The kinds of the two surfaces, in the order its pcurves have; `None`
    /// for a curve no two surfaces made.
    pub between: Option<[SurfaceKind; 2]>,
    /// How its start and its end stopped.
    pub ends: [CurveEnd; 2],
}

/// Two parameters are one within this part of the curve's range.
const SAME_PARAMETER: f64 = 1.0e-9;

/// The ends of a curve that is closed.
pub const CLOSED_ENDS: [CurveEnd; 2] = [CurveEnd::Closed; 2];
/// The ends of a curve that runs from edge to edge.
pub const EDGE_TO_EDGE: [CurveEnd; 2] = [CurveEnd::SurfaceEdge; 2];

impl CurveAccount {
    /// An exact curve, closed or running from edge to edge; its surfaces
    /// are named where the pair's curves are handed out
    /// ([`CurveOnSurface::placed`]).
    pub fn exact(method: CurveMethod, is_closed: bool) -> Self {
        Self {
            certainty: CurveCertainty::Exact,
            method,
            between: None,
            ends: if is_closed { CLOSED_ENDS } else { EDGE_TO_EDGE },
        }
    }

    /// A followed curve, its gap still to be measured
    /// ([`CurveOnSurface::measured`]).
    pub(crate) fn marched(ends: [CurveEnd; 2]) -> Self {
        Self {
            certainty: CurveCertainty::Marched { error: f64::NAN },
            method: CurveMethod::March,
            between: None,
            ends,
        }
    }

    /// A curve through points each solved for on its own, its gap still to
    /// be measured ([`CurveOnSurface::measured`]).
    pub(crate) fn fitted(ends: [CurveEnd; 2]) -> Self {
        Self {
            certainty: CurveCertainty::Fitted { error: f64::NAN },
            method: CurveMethod::SweptRoots,
            between: None,
            ends,
        }
    }

    /// A curve the caller hands over: no intersection made it.
    pub fn given(is_closed: bool) -> Self {
        Self {
            certainty: CurveCertainty::Exact,
            method: CurveMethod::Given,
            between: None,
            ends: if is_closed {
                CLOSED_ENDS
            } else {
                [CurveEnd::Trimmed; 2]
            },
        }
    }

    /// A line or curve two faces share, that no solve of their surfaces
    /// gave: an edge of one lying in the other, or the edge of an area both
    /// cover.
    pub fn shared(method: CurveMethod, s1: &SurfaceGeometry, s2: &SurfaceGeometry) -> Self {
        Self {
            method,
            between: Some([s1.kind(), s2.kind()]),
            ..Self::given(false)
        }
    }

    /// The account of a piece of the curve; `kept` says which of its ends
    /// are the curve's own.
    pub fn piece(self, kept: [bool; 2]) -> Self {
        let end = |k: usize| match self.ends[k] {
            CurveEnd::Closed => CurveEnd::Trimmed,
            own if kept[k] => own,
            _ => CurveEnd::Trimmed,
        };
        Self {
            ends: [end(0), end(1)],
            ..self
        }
    }

    /// Why the curve gave out, at its start and at its end.
    pub fn stops(&self) -> [Option<CurveStop>; 2] {
        self.ends.map(|end| match end {
            CurveEnd::Stopped(why) => Some(why),
            CurveEnd::Closed
            | CurveEnd::SurfaceEdge
            | CurveEnd::SingularPoint
            | CurveEnd::TangentPoint
            | CurveEnd::Continued
            | CurveEnd::Trimmed => None,
        })
    }
}

impl CurveOnSurface {
    /// The account of the piece between the parameters `from` and `to`: an
    /// end is the curve's own where the piece reaches it.
    pub fn account_between(&self, from: f64, to: f64) -> CurveAccount {
        let (t0, t1) = self.curve_3d.parameter_range();
        let near = SAME_PARAMETER * (t1 - t0);
        self.account
            .piece([(from - t0).abs() <= near, (to - t1).abs() <= near])
    }

    /// The curve with its widest gap from its surfaces read, where it was
    /// fitted.
    pub(crate) fn measured(mut self, (s1, s2): (&SurfaceGeometry, &SurfaceGeometry)) -> Self {
        let gap = || widest_gap(&self, s1, s2);
        self.account.certainty = match self.account.certainty {
            CurveCertainty::Exact => CurveCertainty::Exact,
            CurveCertainty::Certified { within } => CurveCertainty::Certified { within },
            CurveCertainty::Marched { .. } => CurveCertainty::Marched { error: gap() },
            CurveCertainty::Fitted { .. } => CurveCertainty::Fitted { error: gap() },
        };
        self
    }

    /// A followed or fitted curve proved to lie on both surfaces, within half
    /// the resolution, where that can be proved: its account says so then.
    ///
    /// So it runs along one arm. Between two arms the surfaces stand apart,
    /// and a curve from one to the other passes a place at least as far from
    /// one of them as half the gap at the narrowest. Where that gap is past
    /// the resolution no such curve is within half of it.
    pub(crate) fn certified(
        mut self,
        surfaces: (&SurfaceGeometry, &SurfaceGeometry),
        tolerance: &Tolerance,
    ) -> Self {
        match self.account.certainty {
            CurveCertainty::Exact | CurveCertainty::Certified { .. } => {}
            CurveCertainty::Marched { .. } | CurveCertainty::Fitted { .. } => {
                if let Ok(within) = bound_curve_once(&self, surfaces, 0.5 * tolerance.linear()) {
                    self.account.certainty = CurveCertainty::Certified { within };
                }
            }
        }
        self
    }

    /// The curve with its surfaces named, and an end standing on a singular
    /// point named so, however the way there stopped.
    pub(crate) fn placed(
        mut self,
        (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
        tolerance: &Tolerance,
    ) -> Self {
        self.account.between = Some([s1.kind(), s2.kind()]);
        let charts = [s1, s2].map(|s| ChartDescriptor::of(s, tolerance));
        let on_singular = |t: f64| {
            let at = self.curve_3d.point_at(t);
            let near = |d| singular_point_near(d, &at, tolerance.linear_reach()).is_some();
            charts.iter().any(|d| near(d))
        };
        let (first, last) = self.curve_3d.parameter_range();
        for (end, t) in self.account.ends.iter_mut().zip([first, last]) {
            let open = match end {
                CurveEnd::SurfaceEdge
                | CurveEnd::TangentPoint
                | CurveEnd::Continued
                | CurveEnd::Stopped(_) => true,
                CurveEnd::Closed | CurveEnd::SingularPoint | CurveEnd::Trimmed => false,
            };
            if open && on_singular(t) {
                *end = CurveEnd::SingularPoint;
            }
        }
        self
    }
}

/// The widest gap between a curve and its images on `s1` and `s2`, read in
/// the middle of each of its knot spans, where a fit strays most.
fn widest_gap(curve: &CurveOnSurface, s1: &SurfaceGeometry, s2: &SurfaceGeometry) -> f64 {
    let knots = &curve.curve_3d.knots;
    let spans = knots.windows(2).filter(|w| w[1] > w[0]);
    spans
        .map(|w| {
            let t = 0.5 * (w[0] + w[1]);
            let at = curve.curve_3d.point_at(t);
            let (a, b) = (curve.curve_uv1.point_at(t), curve.curve_uv2.point_at(t));
            let gap = s1.point_at(a.x, a.y).distance_to(&at);
            gap.max(s2.point_at(b.x, b.y).distance_to(&at))
        })
        .fold(0.0, f64::max)
}
