//! Exact rational torus→NURBS conversion for partial angular windows
//! (PK-312).
//!
//! The full-period conversion (moved here from `surface.rs`)
//! (`exact_full_torus_nurbs`, PK-310) stays byte-stable; this
//! module extends exactness to sub-period windows, which previously
//! fell to the `sample_to_nurbs` fallback whose interpolation sag
//! shrank patch hulls up to 0.13 below the true surface and blinded
//! the SSI seeder's AABB cull (the measured PK-310 wrong-serve class).
//!
//! Construction: each axis's angular span decomposes into the minimum
//! number of equal arcs of at most 90°, each an exact rational
//! quadratic (on-curve endpoints weight 1; tangent-intersection
//! middle control point at radius `1/cos(half_angle)` with weight
//! `cos(half_angle)`). The two axis patterns tensor into a
//! surface-of-revolution patch exactly as in the full-period case.
//! The surface point set is exact (rational arcs lie on the circle)
//! and the control hull circumscribes the patch, so seeding boxes are
//! conservative. The NURBS parameter tracks the angle exactly at arc
//! boundaries and arc midpoints and deviates by a bounded skew in
//! between — the same contract the shipped full-period arm has, and
//! sufficient for every consumer (hull culling plus heuristic Newton
//! seeds refined against the original surfaces).

use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;

/// One axis's rational-arc pattern: control-point plane coordinates
/// `(cos·scale, sin·scale)`, weights, and the clamped quadratic knot
/// vector over the requested range.
pub(super) struct AxisArcPattern {
    /// `(cos(θ)·scale, sin(θ)·scale)` per control point.
    pub(super) plane: Vec<(f64, f64)>,
    /// The rational weights.
    pub(super) weights: Vec<f64>,
    /// The clamped quadratic knot vector over the range.
    pub(super) knots: Vec<f64>,
}

/// Decompose `[range.0, range.1]` (span ≤ 2π + 1e-9) into equal
/// rational-quadratic arcs of at most 90° each.
pub(super) fn axis_arc_pattern(range: (f64, f64)) -> AxisArcPattern {
    let (a, b) = range;
    let span = b - a;
    let arcs = (span / std::f64::consts::FRAC_PI_2 - 1.0e-12)
        .ceil()
        .max(1.0) as usize;
    let step = span / arcs as f64;
    let w_mid = (step * 0.5).pcos();
    let mid_scale = 1.0 / w_mid;
    let mut plane = Vec::with_capacity(2 * arcs + 1);
    let mut weights = Vec::with_capacity(2 * arcs + 1);
    for m in 0..arcs {
        let start = a + step * m as f64;
        plane.push((start.pcos(), start.psin()));
        weights.push(1.0);
        let mid = start + step * 0.5;
        plane.push((mid.pcos() * mid_scale, mid.psin() * mid_scale));
        weights.push(w_mid);
    }
    plane.push((b.pcos(), b.psin()));
    weights.push(1.0);

    let mut knots = Vec::with_capacity(2 * arcs + 4);
    knots.extend([a, a, a]);
    for m in 1..arcs {
        let t = a + step * m as f64;
        knots.extend([t, t]);
    }
    knots.extend([b, b, b]);
    AxisArcPattern {
        plane,
        weights,
        knots,
    }
}

/// Exact rational NURBS of a torus patch over partial angular windows
/// (either span below the full period; spans up to 2π are accepted).
/// See the module docs for the construction and the exactness
/// contract.
pub(super) fn exact_torus_arc_nurbs(
    center: Point3,
    axis: Vec3,
    major_radius: f64,
    minor_radius: f64,
    u_range: (f64, f64),
    v_range: (f64, f64),
) -> NurbsSurface {
    let (perp1, perp2) = crate::geometry::analytic_surfaces::orthonormal_basis(axis);
    let pu = axis_arc_pattern(u_range);
    let pv = axis_arc_pattern(v_range);
    let mut control_points = Vec::with_capacity(pu.plane.len() * pv.plane.len());
    let mut weights = Vec::with_capacity(pu.plane.len() * pv.plane.len());
    // Storage is u-major: index = i_u * num_v + i_v (see
    // `NurbsSurface::control_point`). u is the major angle, v the
    // profile angle.
    for (cu, wu) in pu.plane.iter().zip(pu.weights.iter()) {
        for (cv, wv) in pv.plane.iter().zip(pv.weights.iter()) {
            // Profile control point in (radial, axial) coordinates.
            let rho = major_radius + minor_radius * cv.0;
            let z = minor_radius * cv.1;
            let p = center + (perp1 * cu.0 + perp2 * cu.1) * rho + axis * z;
            control_points.push(p);
            weights.push(wu * wv);
        }
    }
    NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: pu.knots,
        knots_v: pv.knots,
        num_u: pu.plane.len(),
        num_v: pv.plane.len(),
        control_points,
        weights,
    }
}

/// True when the window is a usable angular span for the exact torus
/// conversions: non-degenerate and at most one full period (plus fp
/// slack). Wider or degenerate windows keep the sampling fallback.
pub(super) fn span_within_period(range: (f64, f64)) -> bool {
    let span = range.1 - range.0;
    span > 1.0e-9 && span < std::f64::consts::TAU + 1.0e-9
}

/// Exact rational NURBS of a full torus (see the `to_nurbs_in_range`
/// arm for the measured seeding failure this replaces). 9×9 rational
/// biquadratic; the control hull circumscribes the surface.
pub(super) fn exact_full_torus_nurbs(
    center: Point3,
    axis: Vec3,
    major_radius: f64,
    minor_radius: f64,
    u_range: (f64, f64),
    v_range: (f64, f64),
) -> NurbsSurface {
    let (perp1, perp2) = crate::geometry::analytic_surfaces::orthonormal_basis(axis);
    let s = std::f64::consts::FRAC_1_SQRT_2;
    // Unit-circle 9-CP pattern (four 90° rational-quadratic arcs).
    let pat: [(f64, f64); 9] = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let w: [f64; 9] = [1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0];
    let knots = |range: (f64, f64)| -> Vec<f64> {
        let (a, b) = range;
        let q = |f: f64| a + (b - a) * f;
        vec![
            a,
            a,
            a,
            q(0.25),
            q(0.25),
            q(0.5),
            q(0.5),
            q(0.75),
            q(0.75),
            b,
            b,
            b,
        ]
    };
    let mut control_points = Vec::with_capacity(81);
    let mut weights = Vec::with_capacity(81);
    // Storage is u-major: index = i_u * num_v + i_v (see
    // `NurbsSurface::control_point`). u is the major angle, v the
    // profile angle. (The original PK-310 landing nested the loops
    // the other way — invisible on the full torus because the point
    // SET and hull are unchanged and every consumer is geometric,
    // but the parameter correspondence was transposed; fixed with
    // the PK-312 partial-window arm, where a transpose is a real
    // geometry error.)
    for (cu, wu) in pat.iter().zip(w.iter()) {
        for (cv, wv) in pat.iter().zip(w.iter()) {
            // Profile CP in (radial, axial) coordinates.
            let rho = major_radius + minor_radius * cv.0;
            let z = minor_radius * cv.1;
            let p = center + (perp1 * cu.0 + perp2 * cu.1) * rho + axis * z;
            control_points.push(p);
            weights.push(wu * wv);
        }
    }
    NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: knots(u_range),
        knots_v: knots(v_range),
        control_points,
        num_u: 9,
        num_v: 9,
        weights,
    }
}
