//! The lines of a cylinder or a cone, and the round surface they are run
//! through.

use super::wave::Wave;
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;

/// The straight lines of a cylinder or a cone: at the chart's angle `θ`,
/// the points `from + rim·e(θ) + t (along + spread·e(θ))`, `t` a length.
/// A cone's `t` is measured from its tip, one tip's side negative.
#[derive(Debug, Clone, Copy)]
pub(super) struct Lines {
    from: Point3,
    along: Vec3,
    rim: f64,
    spread: f64,
    e: (Vec3, Vec3),
    /// The chart's `v` for a unit of `t`.
    v_per_t: f64,
}

/// A cylinder, a cone or a ball as the points where
/// `|x|² − pull (x·axis)² = square`, `x` measured from `centre`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Round {
    pub centre: Point3,
    pub axis: Vec3,
    pub pull: f64,
    pub square: f64,
}

impl Lines {
    /// The lines of `surface`; `None` where it has none.
    pub(super) fn of(surface: &SurfaceGeometry) -> Option<Self> {
        match surface {
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            } => Some(Self {
                from: *origin,
                along: axis.normalized()?,
                rim: *radius,
                spread: 0.0,
                e: orthonormal_basis(*axis),
                v_per_t: 1.0 / axis.length(),
            }),
            SurfaceGeometry::Cone {
                apex,
                axis,
                half_angle,
            } => {
                let (sin, cos) = (half_angle.psin(), half_angle.pcos());
                Some(Self {
                    from: *apex,
                    along: axis.normalized()? * cos,
                    rim: 0.0,
                    spread: sin,
                    e: orthonormal_basis(*axis),
                    v_per_t: cos,
                })
            }
            SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Nurbs(_)
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_) => None,
        }
    }

    /// Whether they are a cone's.
    pub(super) fn through_one_tip(&self) -> bool {
        self.spread != 0.0
    }

    /// Numbers that tell one set of lines from another, to choose by.
    pub(super) fn order(&self) -> [f64; 6] {
        let (a, o) = (self.along, self.from);
        [a.x, a.y, a.z, o.x, o.y, o.z]
    }

    pub(super) fn point(&self, theta: f64, t: f64) -> Point3 {
        let e = self.e.0 * theta.pcos() + self.e.1 * theta.psin();
        self.from + e * (self.rim + t * self.spread) + self.along * t
    }

    /// The chart's `v` at `t`.
    pub(super) fn v(&self, t: f64) -> f64 {
        t * self.v_per_t
    }

    /// The `t` between the chart rows `v`, widened by half on each side.
    pub(super) fn window(&self, v: (f64, f64), least: f64) -> (f64, f64) {
        let (a, b) = (v.0 / self.v_per_t, v.1 / self.v_per_t);
        let pad = (0.5 * (b - a).abs()).max(least);
        (a.min(b) - pad, a.max(b) + pad)
    }

    /// The angle and the `t` of the point of the lines nearest `p`, were
    /// `p` on them.
    pub(super) fn chart_of(&self, p: Point3) -> (f64, f64) {
        let x = p - self.from;
        let cos_or_one = self.along.length();
        let t = x.dot(&self.along) / (cos_or_one * cos_or_one);
        let theta = x.dot(&self.e.1).patan2(x.dot(&self.e.0));
        let behind = self.rim + t * self.spread < 0.0;
        let turn = if behind { std::f64::consts::PI } else { 0.0 };
        (theta + turn, t)
    }

    /// The waves `a, b, c` for which the line at `θ` meets `round` where
    /// `a t² + b t + c = 0`.
    pub(super) fn meet(&self, round: &Round) -> [Wave; 3] {
        let x = self.from - round.centre;
        let axis = round.axis;
        let dot = |p: Vec3| (p.dot(&self.e.0), p.dot(&self.e.1));
        // Each of the four numbers the quadratic is made of, along θ.
        let wave = |k: f64, (c, s): (f64, f64), by: f64| Wave::first(k, c * by, s * by);
        let start_on_axis = wave(x.dot(&axis), dot(axis), self.rim);
        let way_on_axis = wave(self.along.dot(&axis), dot(axis), self.spread);
        // |start|², start·way and |way|²; e(θ) is square to `along`.
        let start_start = wave(x.dot(&x) + self.rim * self.rim, dot(x), 2.0 * self.rim);
        let start_way = wave(
            x.dot(&self.along) + self.rim * self.spread,
            dot(x),
            self.spread,
        );
        let way_way = Wave::first(1.0, 0.0, 0.0);
        let less = |whole: Wave, a: Wave, b: Wave| whole.plus(a.product(b).times(-round.pull));
        [
            less(way_way, way_on_axis, way_on_axis),
            less(start_way, start_on_axis, way_on_axis).times(2.0),
            less(start_start, start_on_axis, start_on_axis).plus(Wave::first(
                -round.square,
                0.0,
                0.0,
            )),
        ]
    }
}

impl Round {
    /// The slope of the equation at `x` from the centre, and how it changes
    /// along `x`: the equation is of degree two, and both are one map.
    ///
    /// Not inlined: rustc 1.99's register coalescer crashes on a function
    /// holding several copies of it vectorised.
    #[inline(never)]
    pub(super) fn bent(&self, x: Vec3) -> Vec3 {
        (x - self.axis * (self.pull * x.dot(&self.axis))) * 2.0
    }

    /// `surface` as a round one; `None` where it is not a cylinder, a cone
    /// or a ball.
    pub(super) fn of(surface: &SurfaceGeometry) -> Option<Self> {
        match surface {
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            } => Some(Self {
                centre: *origin,
                axis: axis.normalized()?,
                pull: 1.0,
                square: radius * radius,
            }),
            SurfaceGeometry::Cone {
                apex,
                axis,
                half_angle,
            } => {
                let cos = half_angle.pcos();
                Some(Self {
                    centre: *apex,
                    axis: axis.normalized()?,
                    pull: 1.0 / (cos * cos),
                    square: 0.0,
                })
            }
            SurfaceGeometry::Sphere {
                center,
                radius,
                axis,
            } => Some(Self {
                centre: *center,
                axis: axis.normalized()?,
                pull: 0.0,
                square: radius * radius,
            }),
            SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Nurbs(_)
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_) => None,
        }
    }
}
