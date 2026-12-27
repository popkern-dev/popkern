//! A proved bound on how far an intersection curve lies from the two
//! surfaces it was followed along.
//!
//! The curve's knots cut it into pieces on which it, its two pcurves and
//! both surfaces are smooth. Over a piece the difference between the curve
//! and a pcurve's image is enclosed by its Taylor form, whose last term is
//! taken over the whole piece and not at a point, so no place between two
//! readings goes unseen. A piece whose bound is too wide is halved.

use super::pcurve_jet::{PcurveJet, PcurveJetSource};
use super::seam_state::{SeriesVec, image_series};
use super::surface_jet::SurfaceJetSource;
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

/// A curve in the plane, read one smooth span at a time.
struct Flat(PcurveJetSource);

impl Flat {
    fn new(curve: &NurbsCurve) -> Result<Self, CertifyDecline> {
        let (t_start, t_end) = curve.parameter_range();
        let geometry = PcurveGeometry::Nurbs(curve.clone());
        let pcurve = Pcurve {
            geometry,
            t_start,
            t_end,
        };
        Ok(Self(PcurveJetSource::new(&pcurve)?))
    }

    /// The jet over `at`, a part of the span that holds `middle`.
    fn over(&self, at: Interval, middle: f64) -> Result<PcurveJet, CertifyDecline> {
        let spans = self.0.spans_touching(Interval::point(middle));
        let span = spans.first().ok_or(CertifyDecline::Uncovered)?;
        self.0.jet_in(at, *span)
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

    fn over(&self, at: Interval, middle: f64) -> Result<SeriesVec, CertifyDecline> {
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
    let space = InSpace::new(&curve.curve_3d)?;
    let mut images = [
        Image::new(s1, &curve.curve_uv1)?,
        Image::new(s2, &curve.curve_uv2)?,
    ];
    // Cut at every knot: a piece lies in one span of each curve.
    let mut cuts = vec![range.0, range.1];
    cuts.extend(space.level.0.breaks());
    cuts.extend(images.iter().flat_map(|i| i.pcurve.0.breaks()));
    cuts.retain(|t| *t >= range.0 && *t <= range.1);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let narrowest = NARROWEST * (range.1 - range.0);
    let mut left: Vec<(f64, f64)> = cuts.windows(2).map(|w| (w[0], w[1])).collect();
    let mut room = FEWEST_PIECES.max(PIECES_A_SPAN * left.len());
    let mut proved = 0.0_f64;
    while let Some((lo, hi)) = left.pop() {
        let whole = Interval::spanning(lo, hi);
        let (mut reached, mut surely) = (0.0_f64, 0.0_f64);
        for image in &mut images {
            let (most, least) = image.apart(&space, whole)?;
            (reached, surely) = (reached.max(most), surely.max(least));
        }
        if reached <= within {
            proved = proved.max(reached);
            continue;
        }
        let middle = 0.5 * (lo + hi);
        if surely > within || room == 0 || hi - lo <= narrowest {
            return Err(CurveBoundDecline::TooWide {
                asked: within,
                reached,
                at: (middle - range.0) / (range.1 - range.0),
            });
        }
        room -= 1;
        left.extend([(lo, middle), (middle, hi)]);
    }
    Ok(proved)
}

impl Image {
    fn new(surface: &SurfaceGeometry, pcurve: &NurbsCurve) -> Result<Self, CertifyDecline> {
        Ok(Self {
            surface: SurfaceJetSource::new(surface)?,
            pcurve: Flat::new(pcurve)?,
        })
    }

    /// The most the image and the curve are apart over `at`, and what they
    /// are surely apart by at some place in it.
    fn apart(&mut self, space: &InSpace, at: Interval) -> Result<(f64, f64), CertifyDecline> {
        let middle = at.mid();
        let here = Interval::point(middle);
        let (along, along_here) = (space.over(at, middle)?, space.over(here, middle)?);
        let (chart, chart_here) = (
            self.pcurve.over(at, middle)?,
            self.pcurve.over(here, middle)?,
        );
        let (mut widest, mut surely) = (0.0_f64, f64::INFINITY);
        // Each patch of the surface the piece meets, run on past its knots,
        // is smooth over the whole piece, and every place is on one of them.
        for patch in self.surface.spans_touching(chart.d[0].u, chart.d[0].v)? {
            let mut gap = |chart: &PcurveJet, along: SeriesVec| {
                let jet = self.surface.jet_in(chart.d[0].u, chart.d[0].v, patch)?;
                Ok::<_, CertifyDecline>(along - image_series(&jet, chart))
            };
            let (over, at_middle) = (gap(&chart, along)?, gap(&chart_here, along_here)?);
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
