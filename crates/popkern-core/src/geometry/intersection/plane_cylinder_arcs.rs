//! The arcs a plane leaning a little off a cylinder's axis cuts from it.
//!
//! The section is an ellipse as long as the cylinder is wide over the lean:
//! 120 km from a metre's rod at 2e-5 radians. The whole of it has no use, and
//! a point of it is no nearer its place than that length's rounding. Straight
//! lines in its stead stand off the plane by the lean over the window (2e-4
//! there, where the ends of the next faces' curves were not on them: corpus
//! YG-X 8234). So the arcs beside the cylinder's window are built from their
//! own ends, each a rational quadratic on both surfaces.

use popkern_math::PortableMath;

use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::{Point3, Vec3};

/// The ellipse is met by its arcs from this many windows long.
const LONG: f64 = 64.0;

/// A plane's section of a cylinder. At height `h` on the axis the plane passes
/// it at `x(h)`, along `base` square to it.
pub(super) struct Leaning {
    origin: Point3,
    axis: Vec3,
    basis: (Vec3, Vec3),
    radius: f64,
    /// The angle the plane's normal points along.
    base: f64,
    /// How far off the axis the plane passes at height 0, and how much
    /// nearer for each unit up.
    offset: f64,
    slope: f64,
}

impl Leaning {
    /// Of the plane through `point` with `normal`; `None` where it is square
    /// to the axis.
    pub fn new(
        (point, normal): (Point3, Vec3),
        (origin, axis, radius): (Point3, Vec3, f64),
    ) -> Option<Self> {
        let basis = orthonormal_basis(axis);
        let (n1, n2) = (normal.dot(&basis.0), normal.dot(&basis.1));
        let across = n1.phypot(n2);
        let (offset, slope) = (
            (point - origin).dot(&normal) / across,
            axis.dot(&normal) / across,
        );
        (offset.is_finite() && slope.is_finite()).then(|| Self {
            origin,
            axis,
            basis,
            radius,
            base: n2.patan2(n1),
            offset,
            slope,
        })
    }

    /// Where the plane passes the axis at height `h`.
    fn x(&self, h: f64) -> f64 {
        self.offset - self.slope * h
    }

    /// Half the chord it cuts there; `None` where it passes the cylinder.
    fn half_chord(&self, h: f64) -> Option<f64> {
        let x = self.x(h);
        let square = (self.radius - x) * (self.radius + x);
        (square > 0.0).then(|| square.sqrt())
    }

    /// Whether lines up the cylinder at its middle height stay within `off` of
    /// the section over `window`.
    pub fn is_straight(&self, (lo, hi): (f64, f64), off: f64) -> bool {
        let rise = self.slope.abs() * 0.5 * (hi - lo);
        let chord = self.half_chord(0.5 * (lo + hi));
        rise == 0.0 || chord.is_some_and(|c| rise * self.radius <= off * c)
    }

    /// The arcs of the section over `window`; `None` where the whole ellipse
    /// is the answer. None at all where the plane is no more than `band` in
    /// the cylinder over the window: it touches it there.
    pub fn arcs(&self, (lo, hi): (f64, f64), band: f64) -> Option<Vec<NurbsCurve>> {
        let tall = self.radius / self.slope.abs();
        if tall <= LONG * (hi - lo) {
            return None;
        }
        let (at_lo, at_hi) = (self.x(lo), self.x(hi));
        let one_side = at_lo.signum() == at_hi.signum();
        if one_side && at_lo.abs().min(at_hi.abs()) >= self.radius - band {
            return Some(Vec::new());
        }
        // The angle off `base` the section runs at, at height `h`.
        let open = |h: f64| self.half_chord(h).map(|c| c.patan2(self.x(h)));
        let from = |a: f64, b: f64| self.arc(self.base + a, self.base + b);
        match (open(lo), open(hi)) {
            (Some(a), Some(b)) => Some(vec![from(a, b), from(-a, -b)]),
            // Round the ellipse's end, inside the window.
            (Some(a), None) => Some(vec![self.round_end(a, at_hi)]),
            (None, Some(a)) => Some(vec![self.round_end(a, at_lo)]),
            (None, None) => None,
        }
    }

    /// The arc from angle `a` off the base round the end the plane leaves by,
    /// at `x`, to its mirror.
    fn round_end(&self, a: f64, x: f64) -> NurbsCurve {
        let mirror = if x > 0.0 {
            -a
        } else {
            std::f64::consts::TAU - a
        };
        self.arc(self.base + a, self.base + mirror)
    }

    /// The section from angle `u0` to `u1`, in spans of a quarter turn at most.
    fn arc(&self, u0: f64, u1: f64) -> NurbsCurve {
        let quarter = std::f64::consts::FRAC_PI_2;
        let spans = ((u1 - u0).abs() / quarter).ceil().max(1.0) as usize;
        let half = 0.5 * (u1 - u0) / spans as f64;
        let radial = |u: f64| self.basis.0 * u.pcos() + self.basis.1 * u.psin();
        let height = |u: f64| {
            let x = self.radius * (u - self.base).pcos();
            (self.offset - x) / self.slope
        };
        let place = |u: f64, r: f64, h: f64| self.origin + radial(u) * r + self.axis * h;
        let start = place(u0, self.radius, height(u0));
        let (mut points, mut weights, mut knots) = (vec![start], vec![1.0], vec![0.0; 3]);
        for k in 0..spans {
            let at = |s: f64| u0 + half * (2.0 * k as f64 + s);
            let (a, middle, b) = (at(0.0), at(1.0), at(2.0));
            // Where the tangents at the ends meet: over the chord's middle by
            // this much of the plane's own x, however little it leans.
            let bulge = half.psin() * half.psin() / half.pcos();
            let over = self.radius * (middle - self.base).pcos() * bulge / self.slope;
            let h = 0.5 * (height(a) + height(b)) - over;
            points.push(place(middle, self.radius / half.pcos(), h));
            points.push(place(b, self.radius, height(b)));
            weights.extend([half.pcos(), 1.0]);
            let knot = (k + 1) as f64 / spans as f64;
            knots.extend([knot, knot]);
        }
        knots.push(1.0);
        NurbsCurve {
            degree: 2,
            knots,
            control_points: points,
            weights,
        }
    }
}

#[cfg(test)]
#[path = "plane_cylinder_arcs_tests.rs"]
mod tests;
