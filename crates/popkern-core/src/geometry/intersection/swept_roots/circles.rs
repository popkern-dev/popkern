//! A ring's circles, and the round surface they are run through.
//!
//! A ring is two families of circles: the ones round its tube, one at each
//! angle about the axis, and the ones about the axis, one at each angle
//! round the tube. A circle's points are `middle + cos φ·E₁ + sin φ·E₂`, so
//! where it meets a cylinder, a cone or a ball is a [`Wave`] in `φ`, of
//! which every coefficient is told for a whole range of circles at once.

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

/// The circles of a ring with the surface they meet.
#[derive(Debug, Clone, Copy)]
pub(super) struct Circles {
    family: Family,
    centre: Point3,
    axis: Vec3,
    e: (Vec3, Vec3),
    major: f64,
    minor: f64,
    round: Round,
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
    /// ring or the second is not round.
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
            round: Round::of(other)?,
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
        let point = Interval::point;
        let d = self.centre - self.round.centre;
        let a = self.round.axis;
        let less = |whole: Wave, on_axis: Wave| {
            let squared = on_axis.product(on_axis).times(-self.round.pull);
            whole.plus(squared)
        };
        match self.family {
            Family::RoundTheTube => {
                // x·e(θ), one cosine of its own size and lead.
                let swing = |x: Vec3| {
                    let (c, s) = (x.dot(&self.e.0), x.dot(&self.e.1));
                    Interval::cos(theta - point(s.patan2(c))).scale(c.phypot(s))
                };
                let (d_out, a_out) = (swing(d), swing(a));
                let (big, small) = (self.major, self.minor);
                let whole = Wave::of(
                    point(d.dot(&d) + big * big + small * small - self.round.square)
                        + d_out.scale(2.0 * big),
                    (d_out + point(big)).scale(2.0 * small),
                    point(2.0 * small * d.dot(&self.axis)),
                );
                let on_axis = Wave::of(
                    point(d.dot(&a)) + a_out.scale(big),
                    a_out.scale(small),
                    point(small * self.axis.dot(&a)),
                );
                less(whole, on_axis)
            }
            Family::AboutTheAxis => {
                let rho = point(self.major) + Interval::cos(theta).scale(self.minor);
                let up = Interval::sin(theta).scale(self.minor);
                let along = |x: Vec3| rho.scale(x.dot(&self.e.0));
                let across = |x: Vec3| rho.scale(x.dot(&self.e.1));
                // ρ² + h², its two terms in cos θ gathered.
                let far = point(self.major.powi(2) + self.minor.powi(2))
                    + Interval::cos(theta).scale(2.0 * self.major * self.minor);
                let whole = Wave::of(
                    point(d.dot(&d) - self.round.square) + far + up.scale(2.0 * d.dot(&self.axis)),
                    along(d).scale(2.0),
                    across(d).scale(2.0),
                );
                let on_axis = Wave::of(
                    point(d.dot(&a)) + up.scale(self.axis.dot(&a)),
                    along(a),
                    across(a),
                );
                less(whole, on_axis)
            }
        }
    }

    /// The equation and its slopes at a place.
    pub(super) fn jet(&self, theta: f64, phi: f64) -> Jet {
        let (u, v) = self.chart(theta, phi);
        let ((first_u, first_v), [uu, uv, vv]) = self.slopes(u, v);
        let round = &self.round;
        let x = self.point(theta, phi) - round.centre;
        let slope = round.bent(x);
        let value = 0.5 * slope.dot(&x) - round.square;
        let (f_u, f_v) = (slope.dot(&first_u), slope.dot(&first_v));
        let (bent_u, bent_v) = (round.bent(first_u), round.bent(first_v));
        let f_uu = bent_u.dot(&first_u) + slope.dot(&uu);
        let f_uv = bent_u.dot(&first_v) + slope.dot(&uv);
        let f_vv = bent_v.dot(&first_v) + slope.dot(&vv);
        let (first, second) = match self.family {
            Family::RoundTheTube => ([f_u, f_v], [f_uu, f_uv, f_vv]),
            Family::AboutTheAxis => ([f_v, f_u], [f_vv, f_uv, f_uu]),
        };
        Jet {
            value,
            first,
            second,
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
