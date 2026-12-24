//! Closed-form jet enclosures of the analytic surface kinds.
//!
//! Each formula replicates the kernel's evaluator
//! (`analytic_surfaces.rs`) with the same float frame vectors from
//! [`orthonormal_basis`], so the enclosed surface is the one the
//! kernel evaluates. Only `cos`/`sin`/`tan` are transcendental and
//! carry the libm widening of [`Interval::cos`].

use super::interval_vec::IntervalVec3;
use super::surface_jet::{JET_ORDERS, MAX_JET_ORDER, SurfaceJet, jet_slots};
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::{Point3, Vec3};
use popkern_math::interval::Interval;

/// An analytic surface with its evaluation frame resolved.
#[derive(Debug, Clone, Copy)]
pub enum AnalyticJetSource {
    /// `O + u·U + v·V`.
    Plane {
        /// Origin.
        origin: Point3,
        /// u axis.
        u_axis: Vec3,
        /// v axis.
        v_axis: Vec3,
    },
    /// `O + r(cos u·e1 + sin u·e2) + v·a`.
    Cylinder {
        /// Axis origin.
        origin: Point3,
        /// Axis.
        axis: Vec3,
        /// Frame from [`orthonormal_basis`].
        frame: (Vec3, Vec3),
        /// Radius.
        radius: f64,
    },
    /// `apex + v·a + v·tan(h)(cos u·e1 + sin u·e2)`.
    Cone {
        /// Apex.
        apex: Point3,
        /// Axis.
        axis: Vec3,
        /// Frame from [`orthonormal_basis`].
        frame: (Vec3, Vec3),
        /// Half-angle.
        half_angle: f64,
    },
    /// `C + r(sin v cos u·e1 + sin v sin u·e2 + cos v·a)`, the pole
    /// `a = axis` and `(e1, e2)` its [`frame_of`] (the evaluator's
    /// chart: `sphere_to_world`).
    Sphere {
        /// Center.
        center: Point3,
        /// Radius.
        radius: f64,
        /// Pole direction.
        axis: Vec3,
    },
    /// `C + (R + r cos v)(cos u·e1 + sin u·e2) + r sin v·a`.
    Torus {
        /// Center.
        center: Point3,
        /// Axis.
        axis: Vec3,
        /// Frame from [`orthonormal_basis`].
        frame: (Vec3, Vec3),
        /// Major radius.
        major: f64,
        /// Minor radius.
        minor: f64,
    },
}

/// Frame of an axis, as the kernel's evaluator builds it.
pub fn frame_of(axis: Vec3) -> (Vec3, Vec3) {
    orthonormal_basis(axis)
}

/// `d^k/dx^k cos x` over `x`, from the enclosures of `cos x`, `sin x`.
fn cos_deriv(k: usize, c: Interval, s: Interval) -> Interval {
    match k % 4 {
        0 => c,
        1 => -s,
        2 => -c,
        _ => s,
    }
}

/// `d^k/dx^k sin x`.
fn sin_deriv(k: usize, c: Interval, s: Interval) -> Interval {
    match k % 4 {
        0 => s,
        1 => c,
        2 => -s,
        _ => -c,
    }
}

fn v3(v: Vec3) -> IntervalVec3 {
    IntervalVec3::from_vec(v)
}

fn p3(p: Point3) -> IntervalVec3 {
    IntervalVec3::from_point(p)
}

/// `a·e1 + b·e2`.
fn comb(frame: (Vec3, Vec3), a: Interval, b: Interval) -> IntervalVec3 {
    v3(frame.0).scale(a) + v3(frame.1).scale(b)
}

impl AnalyticJetSource {
    /// Enclosure of every partial up to order 6 over the box.
    pub fn jet(&self, u: Interval, v: Interval) -> SurfaceJet {
        self.jet_to(u, v, MAX_JET_ORDER)
    }

    /// Enclosure of every partial up to total order `order` over the
    /// box (higher ones read as unbounded).
    pub fn jet_to(&self, u: Interval, v: Interval, order: usize) -> SurfaceJet {
        let order = order.min(MAX_JET_ORDER);
        let mut jet = SurfaceJet::zero().truncated(order);
        let (cu, su) = (Interval::cos(u), Interval::sin(u));
        let (cv, sv) = (Interval::cos(v), Interval::sin(v));
        for &(k, l) in JET_ORDERS[..jet_slots(order)].iter() {
            let value = match *self {
                AnalyticJetSource::Plane {
                    origin,
                    u_axis,
                    v_axis,
                } => match (k, l) {
                    (0, 0) => p3(origin) + v3(u_axis).scale(u) + v3(v_axis).scale(v),
                    (1, 0) => v3(u_axis),
                    (0, 1) => v3(v_axis),
                    _ => IntervalVec3::ZERO,
                },
                AnalyticJetSource::Cylinder {
                    origin,
                    axis,
                    frame,
                    radius,
                } => {
                    let r = Interval::point(radius);
                    let ring = comb(frame, r * cos_deriv(k, cu, su), r * sin_deriv(k, cu, su));
                    match (k, l) {
                        (0, 0) => p3(origin) + ring + v3(axis).scale(v),
                        (_, 0) => ring,
                        (0, 1) => v3(axis),
                        _ => IntervalVec3::ZERO,
                    }
                }
                AnalyticJetSource::Cone {
                    apex,
                    axis,
                    frame,
                    half_angle,
                } => {
                    let t = Interval::tan_point(half_angle);
                    let ring = comb(frame, t * cos_deriv(k, cu, su), t * sin_deriv(k, cu, su));
                    match (k, l) {
                        (0, 0) => p3(apex) + v3(axis).scale(v) + ring.scale(v),
                        (_, 0) => ring.scale(v),
                        (0, 1) => v3(axis) + ring,
                        (_, 1) => ring,
                        _ => IntervalVec3::ZERO,
                    }
                }
                AnalyticJetSource::Sphere {
                    center,
                    radius,
                    axis,
                } => {
                    let r = Interval::point(radius);
                    let s_l = sin_deriv(l, cv, sv);
                    let z = if k == 0 {
                        r * cos_deriv(l, cv, sv)
                    } else {
                        Interval::point(0.0)
                    };
                    let local = IntervalVec3::new(
                        r * s_l * cos_deriv(k, cu, su),
                        r * s_l * sin_deriv(k, cu, su),
                        z,
                    );
                    // The chart frame, as `sphere_to_world` maps it
                    // (identity for the +Z pole).
                    let local = if axis == Vec3::Z {
                        local
                    } else {
                        let (e1, e2) = orthonormal_basis(axis);
                        v3(e1).scale(local.x) + v3(e2).scale(local.y) + v3(axis).scale(local.z)
                    };
                    if (k, l) == (0, 0) {
                        p3(center) + local
                    } else {
                        local
                    }
                }
                AnalyticJetSource::Torus {
                    center,
                    axis,
                    frame,
                    major,
                    minor,
                } => {
                    let r = Interval::point(minor);
                    let f = if l == 0 {
                        Interval::point(major) + r * cv
                    } else {
                        r * cos_deriv(l, cv, sv)
                    };
                    let ring = comb(frame, f * cos_deriv(k, cu, su), f * sin_deriv(k, cu, su));
                    let axial = if k == 0 {
                        v3(axis).scale(r * sin_deriv(l, cv, sv))
                    } else {
                        IntervalVec3::ZERO
                    };
                    let local = ring + axial;
                    if (k, l) == (0, 0) {
                        p3(center) + local
                    } else {
                        local
                    }
                }
            };
            jet.set(k, l, value);
        }
        jet
    }
}
