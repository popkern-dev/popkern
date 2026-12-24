//! Interval vectors in 3D (surface jets) and 2D (pcurve jets).

use crate::geometry::{Point3, Vec3};
use popkern_math::interval::Interval;
use std::ops::{Add, Neg, Sub};

/// A 3-vector of intervals: a box enclosing an unknown vector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntervalVec3 {
    /// x component.
    pub x: Interval,
    /// y component.
    pub y: Interval,
    /// z component.
    pub z: Interval,
}

/// The length of a vector, rounded.
fn length([x, y, z]: [f64; 3]) -> f64 {
    (x * x + y * y + z * z).sqrt()
}

impl IntervalVec3 {
    /// The zero vector (exact).
    pub const ZERO: IntervalVec3 = IntervalVec3 {
        x: Interval::ZERO,
        y: Interval::ZERO,
        z: Interval::ZERO,
    };

    /// Unbounded in every component.
    pub const ENTIRE: IntervalVec3 = IntervalVec3 {
        x: Interval::ENTIRE,
        y: Interval::ENTIRE,
        z: Interval::ENTIRE,
    };

    /// From three intervals.
    pub fn new(x: Interval, y: Interval, z: Interval) -> IntervalVec3 {
        IntervalVec3 { x, y, z }
    }

    /// From its three components.
    pub fn from_array([x, y, z]: [Interval; 3]) -> IntervalVec3 {
        IntervalVec3 { x, y, z }
    }

    /// The exact vector with these float components.
    pub fn from_vec(v: Vec3) -> IntervalVec3 {
        IntervalVec3::new(
            Interval::point(v.x),
            Interval::point(v.y),
            Interval::point(v.z),
        )
    }

    /// The exact position vector of a point.
    pub fn from_point(p: Point3) -> IntervalVec3 {
        IntervalVec3::new(
            Interval::point(p.x),
            Interval::point(p.y),
            Interval::point(p.z),
        )
    }

    /// Scale every component by an interval.
    pub fn scale(self, k: Interval) -> IntervalVec3 {
        IntervalVec3::new(self.x * k, self.y * k, self.z * k)
    }

    /// Dot product.
    pub fn dot(self, o: IntervalVec3) -> Interval {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    /// Cross product.
    pub fn cross(self, o: IntervalVec3) -> IntervalVec3 {
        IntervalVec3::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    /// Squared length, from squares (never negative).
    pub fn norm_sqr(self) -> Interval {
        self.x.sqr() + self.y.sqr() + self.z.sqr()
    }

    /// Length.
    pub fn norm(self) -> Interval {
        self.norm_sqr().sqrt()
    }

    /// No vector in the box is longer.
    ///
    /// The five roundings of the sum under the root are at most 3u of it
    /// (`u = 2⁻⁵³`), so 1.5u of the root, and rounding the root adds u/2:
    /// under two ulps in all, and two steps cover it.
    pub fn norm_upper(self) -> f64 {
        length([self.x.mag(), self.y.mag(), self.z.mag()])
            .next_up()
            .next_up()
    }

    /// No vector in the box is shorter ([`Self::norm_upper`]'s rounding,
    /// the other way; one step came out above the truth in 27 of 400,000
    /// random vectors).
    pub fn norm_lower(self) -> f64 {
        length([self.x.mig(), self.y.mig(), self.z.mig()])
            .next_down()
            .next_down()
            .max(0.0)
    }

    /// Component-wise hull.
    pub fn hull(self, o: IntervalVec3) -> IntervalVec3 {
        IntervalVec3::new(self.x.hull(o.x), self.y.hull(o.y), self.z.hull(o.z))
    }

    /// True when `v` lies in the box.
    pub fn contains(self, v: Vec3) -> bool {
        self.x.contains(v.x) && self.y.contains(v.y) && self.z.contains(v.z)
    }

    /// True when every component is finite.
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// The midpoint vector.
    pub fn mid(self) -> Vec3 {
        Vec3::new(self.x.mid(), self.y.mid(), self.z.mid())
    }
}

impl Add for IntervalVec3 {
    type Output = IntervalVec3;
    fn add(self, o: IntervalVec3) -> IntervalVec3 {
        IntervalVec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}

impl Sub for IntervalVec3 {
    type Output = IntervalVec3;
    fn sub(self, o: IntervalVec3) -> IntervalVec3 {
        IntervalVec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}

impl Neg for IntervalVec3 {
    type Output = IntervalVec3;
    fn neg(self) -> IntervalVec3 {
        IntervalVec3::new(-self.x, -self.y, -self.z)
    }
}

/// A 2-vector of intervals: a `(u, v)` parameter box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntervalVec2 {
    /// u component.
    pub u: Interval,
    /// v component.
    pub v: Interval,
}

impl IntervalVec2 {
    /// From two intervals.
    pub fn new(u: Interval, v: Interval) -> IntervalVec2 {
        IntervalVec2 { u, v }
    }

    /// Scale both components by an interval.
    pub fn scale(self, k: Interval) -> IntervalVec2 {
        IntervalVec2::new(self.u * k, self.v * k)
    }

    /// Component-wise hull.
    pub fn hull(self, o: IntervalVec2) -> IntervalVec2 {
        IntervalVec2::new(self.u.hull(o.u), self.v.hull(o.v))
    }

    /// True when `(u, v)` lies in the box.
    pub fn contains(self, u: f64, v: f64) -> bool {
        self.u.contains(u) && self.v.contains(v)
    }

    /// True when both components are finite.
    pub fn is_finite(self) -> bool {
        self.u.is_finite() && self.v.is_finite()
    }
}

impl Add for IntervalVec2 {
    type Output = IntervalVec2;
    fn add(self, o: IntervalVec2) -> IntervalVec2 {
        IntervalVec2::new(self.u + o.u, self.v + o.v)
    }
}

impl Sub for IntervalVec2 {
    type Output = IntervalVec2;
    fn sub(self, o: IntervalVec2) -> IntervalVec2 {
        IntervalVec2::new(self.u - o.u, self.v - o.v)
    }
}
