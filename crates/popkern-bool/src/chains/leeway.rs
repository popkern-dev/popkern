//! How far sideways a curve may stand from where its surfaces meet.
//!
//! A curve is held to both its surfaces, not to the place they meet: it may
//! stand from it by as much as it is off the two over the sine of the angle
//! they cross at, and where they touch as far as the two, bending apart as
//! they do there, take to part by that much: the same for a long curve and
//! a short one ending at one touch. Nearer an edge than that, the
//! curve can't be told from it. What is read is how far off the curve is at
//! the very point, never the most it is allowed: beside a touch 1e-5 from an
//! edge the allowed gap says 5e-6 and the curve's own 1e-8.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::intersection::contact_classify::relative_bending;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::tolerance::Tolerance;

use super::Side;

/// The least a point is counted off a surface, in resolutions: the rounding
/// of points and feet in a part of any size the kernel takes.
const LEAST_OFF: f64 = 1.0e-3;

/// How a place stands to the two surfaces.
#[derive(Clone, Copy)]
pub(super) struct Standing {
    /// Its distances from the two together: how far apart they stand there.
    off: f64,
    /// The sine of the angle they cross at there; none at a pole or a tip.
    sine: Option<f64>,
    /// How fast the two bend apart there, along the gap's two directions.
    bending: Option<[f64; 2]>,
}

/// A curve's leeway, read point by point.
#[derive(Clone, Copy)]
pub(super) struct Leeway<'a> {
    curve: &'a CurveOnSurface,
    sides: [Side<'a>; 2],
    /// The size of the smaller face: no leeway is wider.
    size: f64,
    /// Two places are one within this.
    pub reach: f64,
    least: f64,
}

/// `curve`'s point at `t`, which may lie a turn past a closed curve's range.
pub(super) fn at(curve: &NurbsCurve, t: f64) -> Point3 {
    let (t0, t1) = curve.parameter_range();
    curve.point_at(if t > t1 { t - (t1 - t0) } else { t })
}

impl<'a> Leeway<'a> {
    pub fn of(
        curve: &'a CurveOnSurface,
        sides: [Side<'a>; 2],
        size: f64,
        tolerance: &Tolerance,
    ) -> Self {
        Self {
            curve,
            sides,
            size,
            reach: tolerance.linear_reach(),
            least: LEAST_OFF * tolerance.linear(),
        }
    }

    /// The curve's chart point on side `k` at `t`.
    pub fn chart(&self, k: usize, t: f64) -> (f64, f64) {
        let q = at([&self.curve.curve_uv1, &self.curve.curve_uv2][k], t);
        (q.x, q.y)
    }

    /// The surface of side `k`.
    pub fn surface(&self, k: usize) -> &'a popkern_core::geometry::surface::SurfaceGeometry {
        self.sides[k].surface
    }

    /// The curve's point at `t`.
    pub fn point(&self, t: f64) -> Point3 {
        at(&self.curve.curve_3d, t)
    }

    /// The leeway of a point this far off, at such an angle, the surfaces
    /// bending apart so. Along a direction they hardly part in, the curve
    /// runs: how far it stands sideways is said by the other.
    fn over(&self, off: f64, sine: Option<f64>, bending: Option<[f64; 2]>) -> f64 {
        let stiffest = bending.map_or(0.0, |[a, b]| a.abs().max(b.abs()));
        let touching = (2.0 * off / stiffest.max(2.0 / self.size)).sqrt();
        let crossing = sine.map_or(f64::INFINITY, |s| off / s.max(f64::MIN_POSITIVE));
        crossing.min(touching).max(self.reach)
    }

    fn standing(&self, p: &Point3, uv: [Option<(f64, f64)>; 2]) -> Standing {
        let mut off: f64 = 0.0;
        let mut normals = [None; 2];
        for k in 0..2 {
            let surface = self.sides[k].surface;
            let Some((u, v)) = uv[k] else {
                continue;
            };
            off += surface.point_at(u, v).distance_to(p);
            normals[k] = surface.normal_at(u, v).normalized();
        }
        let sine = match normals {
            [Some(a), Some(b)] => Some(a.cross(&b).length()),
            _ => None,
        };
        let bending = match uv {
            [Some(a), Some(b)] => {
                relative_bending((self.sides[0].surface, a), (self.sides[1].surface, b))
            }
            _ => None,
        };
        Standing { off, sine, bending }
    }

    /// The most the leeway comes to at a place standing so: what the curve
    /// is allowed to be off, where the surfaces are as good as parallel.
    pub fn most(&self, standing: Standing) -> f64 {
        let allowed = self.reach + self.curve.account.certainty.gap();
        self.over(allowed.max(standing.off), Some(0.0), standing.bending)
    }

    /// How a place found on both surfaces stands to them.
    pub fn place(&self, p: &Point3) -> Standing {
        self.standing(p, self.sides.map(|s| s.surface.closest_point(p)))
    }

    /// How a place on side `k`'s own boundary stands. Within the resolution
    /// of the other surface the edge lies on it as far as anything can say,
    /// and the two may cross anywhere there: its distance counts, so every
    /// curve beside the place reads one touch. Farther off, that distance is
    /// where the edge is, and only its stray from its own surface is error.
    pub fn edge(&self, k: usize, p: &Point3) -> Standing {
        let from = |s: Side<'_>| {
            let foot = s.surface.closest_point(p);
            foot.map_or(0.0, |(u, v)| s.surface.point_at(u, v).distance_to(p))
        };
        let (stray, apart) = (from(self.sides[k]), from(self.sides[1 - k]));
        Standing {
            off: if apart <= self.reach {
                stray + apart
            } else {
                stray
            },
            ..self.place(p)
        }
    }

    /// How the curve itself stands at `t`. Its chart points say where to
    /// look; one that misses the curve by more than rounding says how good the
    /// chart is, not the curve, and the nearest place of the surface is asked
    /// for instead (beside a pole a circle lying on a ball to rounding had
    /// charts 1e-7 off it, and two crossings 1.2e-7 deep were taken for one).
    pub fn here(&self, t: f64) -> Standing {
        let p = self.point(t);
        let foot = |k: usize| {
            let surface = self.sides[k].surface;
            let off = |uv: (f64, f64)| surface.point_at(uv.0, uv.1).distance_to(&p);
            let chart = self.chart(k, t);
            if off(chart) <= self.least {
                return Some(chart);
            }
            let nearest = surface.closest_point(&p);
            nearest.filter(|&uv| off(uv) < off(chart)).or(Some(chart))
        };
        self.standing(&p, [foot(0), foot(1)])
    }

    /// Whether the curve at `t` passes through `p`, standing so.
    pub fn passes(&self, t: f64, p: &Point3, standing: Standing) -> bool {
        let here = self.here(t);
        let sine = match (here.sine, standing.sine) {
            (Some(a), Some(b)) => Some(a.min(b)),
            _ => None,
        };
        let off = here.off + standing.off + self.least;
        self.point(t).distance_to(p) <= self.over(off, sine, standing.bending)
    }
}
