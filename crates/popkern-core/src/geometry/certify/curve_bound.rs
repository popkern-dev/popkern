//! A proved bound on how far an intersection curve lies from the two
//! surfaces it was followed along.
//!
//! The curve's knots cut it into pieces on which it, its two pcurves and
//! both surfaces are smooth. Over a piece the difference between the curve
//! and a pcurve's image is enclosed by its Taylor form, whose last term is
//! taken over the whole piece and not at a point, so no place between two
//! readings goes unseen. A piece whose bound is too wide is halved.

use super::pcurve_jet::{CurveSpan, PcurveJet, PcurveJetSource};
use super::seam_state::{SeriesVec, image_series};
use super::surface_jet::SurfaceJetSource;
use super::taylor::SEAM_TERMS;
use super::{CertifyDecline, IntervalVec3};
use crate::geometry::Point3;
use crate::geometry::curve::CurveEval;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::pcurve::{Pcurve, PcurveGeometry};
use crate::geometry::surface::SurfaceGeometry;
use popkern_math::interval::Interval;

/// Why no bound was proved.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum CurveBoundDecline {
    /// The curve or a surface has no enclosure.
    #[error(transparent)]
    Side(#[from] CertifyDecline),
    /// The three curves do not run over one range of parameters.
    #[error("the curve and its pcurves run over different ranges")]
    Ranges,
    /// The curve strays further than was asked for there, or no bound
    /// under it was reached.
    #[error("no bound under {asked:e} was reached at {at}: {reached:e}")]
    TooWide {
        /// The bound asked for.
        asked: f64,
        /// The one reached there.
        reached: f64,
        /// Where along the curve, as a share of its parameters.
        at: f64,
    },
}

/// The pieces tried for each knot span, over the whole curve.
const PIECES_A_SPAN: usize = 8;
/// The pieces any curve may take.
const FEWEST_PIECES: usize = 256;
/// The narrowest piece, a share of the whole.
const NARROWEST: f64 = 1.0e-12;
/// What a bound falls by, at least, when its piece is halved: its widest
/// term goes with the fourth power of the piece's size.
const HALVED: f64 = 16.0;
/// The most parts one piece is cut into at a time.
const MOST_PARTS: usize = 64;
/// The share of a near bound a whole one must come under to be worth asking
/// for over the rest of the curve.
const WORTH_CUTTING: f64 = 0.5;

/// A curve in the plane, read one smooth span at a time.
struct Flat {
    source: PcurveJetSource,
    /// The span read last, and which it is.
    span: Option<(Option<usize>, Option<CurveSpan>)>,
}

impl Flat {
    fn new(curve: &NurbsCurve) -> Result<Self, CertifyDecline> {
        let (t_start, t_end) = curve.parameter_range();
        let geometry = PcurveGeometry::Nurbs(curve.clone());
        let pcurve = Pcurve {
            geometry,
            t_start,
            t_end,
        };
        Ok(Self {
            source: PcurveJetSource::new(&pcurve)?,
            span: None,
        })
    }

    /// The jet over `at`, a part of the span that holds `middle`.
    fn over(&mut self, at: Interval, middle: f64) -> Result<PcurveJet, CertifyDecline> {
        let spans = self.source.spans_touching(Interval::point(middle));
        let which = *spans.first().ok_or(CertifyDecline::Uncovered)?;
        let (_, span) = match self.span.take() {
            Some(kept) if kept.0 == which => self.span.insert(kept),
            _ => self.span.insert((which, self.source.span(which))),
        };
        match span {
            Some(span) => span.jet(at),
            None => self.source.jet_in(at, which),
        }
    }
}

/// The curve in space: a flat curve of its `x` and `y`, and one of its `z`.
struct InSpace {
    level: Flat,
    height: Flat,
}

impl InSpace {
    fn new(curve: &NurbsCurve) -> Result<Self, CertifyDecline> {
        let mut heights = curve.clone();
        for p in &mut heights.control_points {
            *p = Point3::new(p.z, 0.0, 0.0);
        }
        Ok(Self {
            level: Flat::new(curve)?,
            height: Flat::new(&heights)?,
        })
    }

    fn over(&mut self, at: Interval, middle: f64) -> Result<SeriesVec, CertifyDecline> {
        let (level, height) = (self.level.over(at, middle)?, self.height.over(at, middle)?);
        let mut factorial = 1.0;
        Ok(SeriesVec::from_coefficients(std::array::from_fn(|k| {
            factorial *= (k as f64).max(1.0);
            let share = Interval::point(1.0) / Interval::point(factorial);
            let (across, up) = (level.d[k], height.d[k]);
            IntervalVec3::new(across.u, across.v, up.u).scale(share)
        })))
    }
}

/// How a surface's partials over a box are enclosed.
#[derive(Clone, Copy)]
enum Read {
    /// From its middle, where the box is small beside its patch.
    Near,
    /// By cutting the box out of its patch.
    Whole,
}

/// A pcurve on its surface.
struct Image {
    surface: SurfaceJetSource,
    pcurve: Flat,
}

/// The least bound proved, no wider than `within`, on how far `curve` lies
/// from the image of either pcurve on its surface: so on how far it lies
/// from both surfaces.
pub fn bound_curve(
    curve: &CurveOnSurface,
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    within: f64,
) -> Result<f64, CurveBoundDecline> {
    let range = curve.curve_3d.parameter_range();
    if [&curve.curve_uv1, &curve.curve_uv2].map(CurveEval::parameter_range) != [range; 2] {
        return Err(CurveBoundDecline::Ranges);
    }
    let mut proof = Proof {
        space: InSpace::new(&curve.curve_3d)?,
        images: [
            Image::new(s1, &curve.curve_uv1)?,
            Image::new(s2, &curve.curve_uv2)?,
        ],
        range,
        within,
    };
    match proof.over_the_curve(Read::Near) {
        // Boxes wider than their middle speaks for are cut out of their
        // patch, at many times the cost, where that is what kept the bound
        // wide: a curve that bends too much for its pieces stays as wide.
        Err(Refused {
            piece: Some(piece), ..
        }) if proof.cutting_helps(piece) => proof
            .over_the_curve(Read::Whole)
            .map_err(|refused| refused.why),
        other => other.map_err(|refused| refused.why),
    }
}

/// Why no bound was proved over the curve.
struct Refused {
    why: CurveBoundDecline,
    /// The piece whose bound stayed too wide, and that bound, where the curve
    /// is not surely too far there.
    piece: Option<((f64, f64), f64)>,
}

impl<W: Into<CurveBoundDecline>> From<W> for Refused {
    fn from(why: W) -> Self {
        Self {
            why: why.into(),
            piece: None,
        }
    }
}

/// What a bound is proved from.
struct Proof {
    space: InSpace,
    images: [Image; 2],
    range: (f64, f64),
    within: f64,
}

impl Proof {
    /// Whether boxes cut out of their patches bound `piece` much closer than
    /// the bound it has.
    fn cutting_helps(&mut self, (piece, near): ((f64, f64), f64)) -> bool {
        self.images.iter().any(|i| i.surface.domain().is_some())
            && self
                .over(piece, Read::Whole)
                .is_ok_and(|(whole, _)| whole <= WORTH_CUTTING * near)
    }

    /// The most the curve is from either image over a piece of it, and what
    /// it is surely from one of them at some place there.
    fn over(&mut self, (lo, hi): (f64, f64), read: Read) -> Result<(f64, f64), CertifyDecline> {
        let whole = Interval::spanning(lo, hi);
        let middle = whole.mid();
        let mut along = |at| self.space.over(at, middle);
        let curve = (along(whole)?, along(Interval::point(middle))?);
        let (mut reached, mut surely) = (0.0_f64, 0.0_f64);
        for image in &mut self.images {
            let (most, least) = image.apart(curve, whole, read)?;
            (reached, surely) = (reached.max(most), surely.max(least));
        }
        Ok((reached, surely))
    }

    /// The bound over every piece of the curve.
    fn over_the_curve(&mut self, read: Read) -> Result<f64, Refused> {
        let (range, within) = (self.range, self.within);
        // Cut at every knot: a piece lies in one span of each curve.
        let mut cuts = vec![range.0, range.1];
        cuts.extend(self.space.level.source.breaks());
        cuts.extend(self.images.iter().flat_map(|i| i.pcurve.source.breaks()));
        cuts.retain(|t| *t >= range.0 && *t <= range.1);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let narrowest = NARROWEST * (range.1 - range.0);
        let mut left: Vec<(f64, f64)> = cuts.windows(2).map(|w| (w[0], w[1])).collect();
        let mut room = FEWEST_PIECES.max(PIECES_A_SPAN * left.len());
        let mut proved = 0.0_f64;
        while let Some((lo, hi)) = left.pop() {
            let (reached, surely) = self.over((lo, hi), read)?;
            if reached <= within {
                proved = proved.max(reached);
                continue;
            }
            // As many parts as it takes to come under the bound, at once.
            let (mut parts, mut expected) = (2, reached / HALVED);
            while expected > within && parts < MOST_PARTS {
                (parts, expected) = (2 * parts, expected / HALVED);
            }
            if surely > within || room < parts - 1 || hi - lo <= narrowest {
                let middle = 0.5 * (lo + hi);
                let why = CurveBoundDecline::TooWide {
                    asked: within,
                    reached,
                    at: (middle - range.0) / (range.1 - range.0),
                };
                let piece = (surely <= within).then_some(((lo, hi), reached));
                return Err(Refused { why, piece });
            }
            room -= parts - 1;
            let end = |k: usize| match k {
                k if k == parts => hi,
                k => lo + (hi - lo) * (k as f64 / parts as f64),
            };
            left.extend((0..parts).map(|k| (end(k), end(k + 1))));
        }
        Ok(proved)
    }
}

impl Image {
    fn new(surface: &SurfaceGeometry, pcurve: &NurbsCurve) -> Result<Self, CertifyDecline> {
        Ok(Self {
            surface: SurfaceJetSource::new(surface)?,
            pcurve: Flat::new(pcurve)?,
        })
    }

    /// The most the image and the curve (its series over `at` and at the
    /// middle of it) are apart over `at`, and what they are surely apart by
    /// at some place in it.
    fn apart(
        &mut self,
        (along, along_here): (SeriesVec, SeriesVec),
        at: Interval,
        read: Read,
    ) -> Result<(f64, f64), CertifyDecline> {
        let middle = at.mid();
        let here = Interval::point(middle);
        let (chart, chart_here) = (
            self.pcurve.over(at, middle)?,
            self.pcurve.over(here, middle)?,
        );
        let (mut widest, mut surely) = (0.0_f64, f64::INFINITY);
        // Each patch of the surface the piece meets, run on past its knots,
        // is smooth over the whole piece, and every place is on one of them.
        for patch in self.surface.spans_touching(chart.d[0].u, chart.d[0].v)? {
            let mut gap = |chart: &PcurveJet, along: SeriesVec| {
                let (u, v, order) = (chart.d[0].u, chart.d[0].v, SEAM_TERMS - 1);
                let near = match read {
                    Read::Near => self.surface.jet_near(u, v, patch, order)?,
                    Read::Whole => None,
                };
                let jet = match near {
                    Some(jet) => jet,
                    None => self.surface.jet_in_to(u, v, patch, order)?,
                };
                Ok::<_, CertifyDecline>(along - image_series(&jet, chart))
            };
            // The middle first: the whole piece is then read from there.
            let at_middle = gap(&chart_here, along_here)?;
            let over = gap(&chart, along)?;
            let offset = at - here;
            let enclosed = IntervalVec3::new(
                at_middle.x.enclose_over(&over.x, offset),
                at_middle.y.enclose_over(&over.y, offset),
                at_middle.z.enclose_over(&over.z, offset),
            );
            widest = widest.max(enclosed.norm_upper());
            surely = surely.min(at_middle.value().norm_lower());
        }
        Ok((widest, surely))
    }
}

#[cfg(test)]
#[path = "curve_bound_tests.rs"]
mod tests;
