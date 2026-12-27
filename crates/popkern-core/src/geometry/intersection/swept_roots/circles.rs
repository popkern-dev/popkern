//! A ring's circles, and the round surface they are run through.
//!
//! A ring is two families of circles: the ones round its tube, one at each
//! angle about the axis, and the ones about the axis, one at each angle
//! round the tube. A circle's points are `middle + cos φ·E₁ + sin φ·E₂`, so
//! where it meets a cylinder, a cone or a ball is a [`Wave`] in `φ`, of
//! which every coefficient is told for a whole range of circles at once.

use super::level_shift::Shifts;
use super::lines::Round;
use super::wave::Wave;
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;
use popkern_math::interval::Interval;

/// Which circles are run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Family {
    /// Round the tube, `θ` the chart's `u` and `φ` its `v`.
    RoundTheTube,
    /// About the axis, `θ` the chart's `v` and `φ` its `u`.
    AboutTheAxis,
}

/// The surface the circles are run through.
#[derive(Debug, Clone, Copy)]
enum Through {
    Round(Round),
    /// A plane, through a point and square to a unit direction.
    Flat(Point3, Vec3),
}

impl Through {
    fn of(surface: &SurfaceGeometry) -> Option<Self> {
        if let SurfaceGeometry::Plane { origin, normal, .. } = surface {
            return Some(Self::Flat(*origin, normal.normalized()?));
        }
        Round::of(surface).map(Self::Round)
    }

    /// The point its equation is measured from, and its axis.
    fn place(&self) -> (Point3, Vec3) {
        match self {
            Self::Round(round) => (round.centre, round.axis),
            Self::Flat(origin, normal) => (*origin, *normal),
        }
    }

    /// How the equation's slope changes along `x`.
    fn bent(&self, x: Vec3) -> Vec3 {
        match self {
            Self::Round(round) => round.bent(x),
            Self::Flat(..) => Vec3::new(0.0, 0.0, 0.0),
        }
    }
}

/// The circles of a ring with the surface they meet.
#[derive(Debug, Clone)]
pub(super) struct Circles {
    family: Family,
    centre: Point3,
    axis: Vec3,
    e: (Vec3, Vec3),
    major: f64,
    minor: f64,
    through: Through,
    /// What the equation's level is taken to be off by, along `θ`.
    pub shifts: Shifts,
}

/// The surface's equation at a point of the ring, with its slopes.
#[derive(Debug, Clone, Copy)]
pub(super) struct Jet {
    pub value: f64,
    /// By `θ` and by `φ`.
    pub first: [f64; 2],
    /// By `θθ`, `θφ` and `φφ`.
    pub second: [f64; 3],
}

impl Circles {
    /// The circles of `ring` through `other`; `None` where the first is no
    /// ring or the second is neither round nor flat.
    pub(super) fn of(
        family: Family,
        ring: &SurfaceGeometry,
        other: &SurfaceGeometry,
    ) -> Option<Self> {
        let SurfaceGeometry::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } = ring
        else {
            return None;
        };
        Some(Self {
            family,
            centre: *center,
            axis: axis.normalized()?,
            e: orthonormal_basis(*axis),
            major: *major_radius,
            minor: *minor_radius,
            through: Through::of(other)?,
            shifts: Shifts::default(),
        })
    }

    /// The chart's `(u, v)` of a place on the circles.
    pub(super) fn chart(&self, theta: f64, phi: f64) -> (f64, f64) {
        match self.family {
            Family::RoundTheTube => (theta, phi),
            Family::AboutTheAxis => (phi, theta),
        }
    }

    pub(super) fn point(&self, theta: f64, phi: f64) -> Point3 {
        let (u, v) = self.chart(theta, phi);
        let out = self.e.0 * u.pcos() + self.e.1 * u.psin();
        self.centre
            + out * (self.major + self.minor * v.pcos())
            + self.axis * (self.minor * v.psin())
    }

    /// The angles of the ring's point nearest `p`, `p` off its axis.
    pub(super) fn angles_of(&self, p: Point3) -> (f64, f64) {
        let x = p - self.centre;
        let (a, b) = (x.dot(&self.e.0), x.dot(&self.e.1));
        let u = b.patan2(a);
        let v = x.dot(&self.axis).patan2(a.phypot(b) - self.major);
        match self.family {
            Family::RoundTheTube => (u, v),
            Family::AboutTheAxis => (v, u),
        }
    }

    /// The surface's equation round the circle at `θ`, for every `θ` given.
    pub(super) fn wave(&self, theta: Interval) -> Wave {
        let whole = match &self.through {
            Through::Flat(origin, normal) => self.height(theta, self.centre - *origin, *normal),
            Through::Round(round) => {
                let d = self.centre - round.centre;
                let on_axis = self.height(theta, d, round.axis);
                let squared = on_axis.product(on_axis).times(-round.pull);
                self.square(theta, d, round.square).plus(squared)
            }
        };
        let [k0, others @ ..] = whole.0;
        let [c1, s1, c2, s2] = others;
        Wave([k0 - self.shifts.over(theta), c1, s1, c2, s2])
    }

    /// How far the points of the circle at `θ` are along `a` from a place the
    /// ring's centre is `d` from.
    fn height(&self, theta: Interval, d: Vec3, a: Vec3) -> Wave {
        let point = Interval::point;
        match self.family {
            Family::RoundTheTube => {
                let out = self.swing(theta, a);
                Wave::of(
                    point(d.dot(&a)) + out.scale(self.major),
                    out.scale(self.minor),
                    point(self.minor * self.axis.dot(&a)),
                )
            }
            Family::AboutTheAxis => {
                let rho = point(self.major) + Interval::cos(theta).scale(self.minor);
                let up = Interval::sin(theta).scale(self.minor);
                Wave::of(
                    point(d.dot(&a)) + up.scale(self.axis.dot(&a)),
                    rho.scale(a.dot(&self.e.0)),
                    rho.scale(a.dot(&self.e.1)),
                )
            }
        }
    }

    /// The square of their distance from that place, less `square`.
    fn square(&self, theta: Interval, d: Vec3, square: f64) -> Wave {
        let point = Interval::point;
        let (big, small) = (self.major, self.minor);
        match self.family {
            Family::RoundTheTube => {
                let out = self.swing(theta, d);
                Wave::of(
                    point(d.dot(&d) + big * big + small * small - square) + out.scale(2.0 * big),
                    (out + point(big)).scale(2.0 * small),
                    point(2.0 * small * d.dot(&self.axis)),
                )
            }
            Family::AboutTheAxis => {
                let rho = point(big) + Interval::cos(theta).scale(small);
                let up = Interval::sin(theta).scale(small);
                // ρ² + h², its two terms in cos θ gathered.
                let far = point(big.powi(2) + small.powi(2))
                    + Interval::cos(theta).scale(2.0 * big * small);
                Wave::of(
                    point(d.dot(&d) - square) + far + up.scale(2.0 * d.dot(&self.axis)),
                    rho.scale(2.0 * d.dot(&self.e.0)),
                    rho.scale(2.0 * d.dot(&self.e.1)),
                )
            }
        }
    }

    /// `x` along the direction out at `θ`: one cosine of its own size and
    /// lead.
    fn swing(&self, theta: Interval, x: Vec3) -> Interval {
        let (c, s) = (x.dot(&self.e.0), x.dot(&self.e.1));
        Interval::cos(theta - Interval::point(s.patan2(c))).scale(c.phypot(s))
    }

    /// The equation and its slopes at a place.
    pub(super) fn jet(&self, theta: f64, phi: f64) -> Jet {
        let (u, v) = self.chart(theta, phi);
        let ((first_u, first_v), [uu, uv, vv]) = self.slopes(u, v);
        let (from, axis) = self.through.place();
        let x = self.point(theta, phi) - from;
        let bent = |x: Vec3| self.through.bent(x);
        let (value, slope) = match &self.through {
            Through::Round(round) => {
                let slope = round.bent(x);
                (0.5 * slope.dot(&x) - round.square, slope)
            }
            Through::Flat(..) => (axis.dot(&x), axis),
        };
        let (f_u, f_v) = (slope.dot(&first_u), slope.dot(&first_v));
        let (bent_u, bent_v) = (bent(first_u), bent(first_v));
        let f_uu = bent_u.dot(&first_u) + slope.dot(&uu);
        let f_uv = bent_u.dot(&first_v) + slope.dot(&uv);
        let f_vv = bent_v.dot(&first_v) + slope.dot(&vv);
        let ([f_t, f_p], [f_tt, f_tp, f_pp]) = match self.family {
            Family::RoundTheTube => ([f_u, f_v], [f_uu, f_uv, f_vv]),
            Family::AboutTheAxis => ([f_v, f_u], [f_vv, f_uv, f_uu]),
        };
        let [off, slope, bend] = self.shifts.at(theta);
        Jet {
            value: value - off,
            first: [f_t - slope, f_p],
            second: [f_tt - bend, f_tp, f_pp],
        }
    }

    /// The ring's point by `u` and `v`, then by `uu`, `uv` and `vv`.
    fn slopes(&self, u: f64, v: f64) -> ((Vec3, Vec3), [Vec3; 3]) {
        let ((su, cu), (sv, cv)) = (u.psin_cos(), v.psin_cos());
        let out = self.e.0 * cu + self.e.1 * su;
        let on = self.e.1 * cu - self.e.0 * su;
        let (up, r) = (self.axis, self.minor);
        let rho = self.major + r * cv;
        let first = (on * rho, (up * cv - out * sv) * r);
        let second = [out * -rho, on * (-r * sv), (up * sv + out * cv) * -r];
        (first, second)
    }

    /// The place beside `(θ, φ)` where two roots are one: the equation and
    /// its slope by `φ` are zero.
    pub(super) fn turn_beside(&self, at: (f64, f64)) -> Option<(f64, f64)> {
        self.newton(at, |j| {
            (
                ([j.first[0], j.first[1]], [j.second[1], j.second[2]]),
                [j.value, j.first[1]],
            )
        })
    }

    /// The place beside `(θ, φ)` where the equation is flat both ways.
    pub(super) fn flat_beside(&self, at: (f64, f64)) -> Option<(f64, f64)> {
        self.newton(at, |j| {
            (
                ([j.second[0], j.second[1]], [j.second[1], j.second[2]]),
                j.first,
            )
        })
    }

    #[allow(clippy::type_complexity)]
    fn newton(
        &self,
        (mut theta, mut phi): (f64, f64),
        rows: impl Fn(Jet) -> (([f64; 2], [f64; 2]), [f64; 2]),
    ) -> Option<(f64, f64)> {
        const STEPS: usize = 40;
        const SETTLED: f64 = 1.0e-13;
        for _ in 0..STEPS {
            let (([a, b], [c, d]), [f, g]) = rows(self.jet(theta, phi));
            let det = a * d - b * c;
            let (x, y) = ((f * d - g * b) / det, (g * a - f * c) / det);
            if !(x.is_finite() && y.is_finite()) || x.phypot(y) > 1.0 {
                return None;
            }
            (theta, phi) = (theta - x, phi - y);
            if x.phypot(y) < SETTLED {
                return Some((theta, phi));
            }
        }
        None
    }
}
