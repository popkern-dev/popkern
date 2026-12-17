//! Crossing certificate for demoted-tangent intersection traces.
//!
//! A tangent-classified seed that marches (the grazing-crossing rescue
//! in `intersect_surfaces_with_handler`) traces either a genuine
//! crossing whose normals merely graze, or a near-contact blob where
//! two touching surfaces stay within tolerance around a corner or
//! boundary. The two are indistinguishable at the seed; they differ in
//! whether the surfaces change SIDE across the traced curve. This
//! module certifies the side change with the analytic operand's O(1)
//! implicit signed distance.

use crate::geometry::analytic_surfaces::analytic_signed_distance;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// True when probes offset to either side of the traced curve land on
/// opposite sides of the analytic operand (implicit signed distance
/// changes sign, each side past the linear reach). Returns false — keeping the pair on the
/// tangency-silent contract — when neither operand is analytic, when
/// the offsets cannot be constructed, or when no probe shows a
/// definite sign change (the near-contact-blob signature).
///
/// A closed trace (`closed`) is also certified by its own inside: see
/// [`closed_loop_certificate`].
pub(super) fn tangential_crossing_certificate(
    surface1: &SurfaceGeometry,
    surface2: &SurfaceGeometry,
    samples: &[MarchSample],
    closed: bool,
    tolerance: &Tolerance,
) -> bool {
    if samples.len() < 3 {
        return false;
    }
    // Pick the implicit (analytic) side and the offset (free-form or
    // second analytic) side. Probing offsets on the non-implicit side
    // keeps the probe points ON one surface while the other provides
    // the side measure.
    let probe_point = samples[samples.len() / 2].point;
    let (implicit, offset_is_surface1) =
        if analytic_signed_distance(surface2, &probe_point).is_some() {
            (surface2, true)
        } else if analytic_signed_distance(surface1, &probe_point).is_some() {
            (surface1, false)
        } else {
            // Two free-form surfaces: a closed trace is still decided by
            // its inside, the gap measured by projection.
            return closed && closed_loop_certificate(surface2, surface1, true, samples, tolerance);
        };
    let offset_surface = if offset_is_surface1 {
        surface1
    } else {
        surface2
    };

    if closed
        && closed_loop_certificate(
            implicit,
            offset_surface,
            offset_is_surface1,
            samples,
            tolerance,
        )
    {
        return true;
    }
    let linear = tolerance.linear();
    let total_len: f64 = samples
        .windows(2)
        .map(|w| w[0].point.distance_to(&w[1].point))
        .sum();

    for idx in [samples.len() / 2, samples.len() / 4, 3 * samples.len() / 4] {
        if idx == 0 || idx + 1 >= samples.len() {
            continue;
        }
        let s = &samples[idx];
        let (u, v) = if offset_is_surface1 {
            (s.u1, s.v1)
        } else {
            (s.u2, s.v2)
        };
        let su = offset_surface.partial_u(u, v);
        let sv = offset_surface.partial_v(u, v);
        let n_ff = su.cross(&sv);
        let t3d = samples[idx + 1].point - samples[idx - 1].point;
        let Some(across) = t3d.cross(&n_ff).normalized() else {
            continue;
        };

        // Offset distance: clear of the |S1-S2| < ε contact band,
        // whose half-width across a crossing at normal angle θ is
        // ~ε/sin θ; capped by the trace scale so probes stay local.
        let (iu, iv) = if offset_is_surface1 {
            (s.u2, s.v2)
        } else {
            (s.u1, s.v1)
        };
        let n_imp = implicit.normal_at(iu, iv);
        let norms = n_ff.length() * n_imp.length();
        if norms < (tolerance.numerical_floor() * crate::tuned_scale().powi(4)) {
            continue;
        }
        let sin_angle = (n_ff.cross(&n_imp).length() / norms).max(1.0e-6);
        let h = (20.0 * linear / sin_angle)
            .min(0.25 * total_len)
            .max(20.0 * linear);

        // Map the 3-D across offset into the offset surface's UV via
        // least squares on the first partials.
        let g00 = su.dot(&su);
        let g01 = su.dot(&sv);
        let g11 = sv.dot(&sv);
        let det = g00 * g11 - g01 * g01;
        if det.abs() < (tolerance.numerical_floor() * crate::tuned_scale().powi(4)) {
            continue;
        }
        let target = across * h;
        let b0 = su.dot(&target);
        let b1 = sv.dot(&target);
        let du = (b0 * g11 - b1 * g01) / det;
        let dv = (b1 * g00 - b0 * g01) / det;

        let p_pos = offset_surface.point_at(u + du, v + dv);
        let p_neg = offset_surface.point_at(u - du, v - dv);
        let (Some(d_pos), Some(d_neg)) = (
            analytic_signed_distance(implicit, &p_pos),
            analytic_signed_distance(implicit, &p_neg),
        ) else {
            continue;
        };
        // Each side is decided past the linear reach (PK-1131), the
        // reach at which the overlap rescue already took the loop for
        // one: inside a loop two tolerances deep the gap never passes a
        // margin of two (scene 791, its probe 7.3e-7 inside).
        if d_pos * d_neg < 0.0 && !tolerance.within_linear(d_pos.abs().min(d_neg.abs())) {
            return true;
        }
    }
    false
}

/// A closed trace round a lens: the gap at the loop's centre and half a
/// radius outside it, on opposite sides past the linear reach. Near its
/// deepest point the gap between the surfaces is a quadratic form, so
/// over any loop where it vanishes (an ellipse, the curvatures differing
/// by direction) it reads its full depth at the centre and −1.25 times
/// that half a radius out, whatever the loop's shape: an offset across
/// the trace by a fixed length crossed a torus's elliptic loop to its
/// far side, where the gap is under the tolerance again, and a lens two
/// tolerances deep (a torus poking 2e-6 out of a sphere, scene 12533)
/// was read as a blob in one operand order and traced in the other.
/// The centre is the samples' centroid, each probe placed on the offset
/// surface by the first partials at its sample; the gap is the implicit
/// side's analytic signed distance, or on a free-form surface the
/// distance to its foot projected from the sample's own parameters,
/// signed by its normal there (two NURBS bodies of revolution lying one
/// in the other, scene 17554).
fn closed_loop_certificate(
    implicit: &SurfaceGeometry,
    offset_surface: &SurfaceGeometry,
    offset_is_surface1: bool,
    samples: &[MarchSample],
    tolerance: &Tolerance,
) -> bool {
    let n = samples.len() as f64;
    let (sx, sy, sz) = samples.iter().fold((0.0, 0.0, 0.0), |(x, y, z), s| {
        (x + s.point.x, y + s.point.y, z + s.point.z)
    });
    let centre = crate::geometry::Point3::new(sx / n, sy / n, sz / n);
    let probe = |s: &MarchSample, t: f64| {
        let (u, v) = if offset_is_surface1 {
            (s.u1, s.v1)
        } else {
            (s.u2, s.v2)
        };
        let su = offset_surface.partial_u(u, v);
        let sv = offset_surface.partial_v(u, v);
        let (g00, g01, g11) = (su.dot(&su), su.dot(&sv), sv.dot(&sv));
        let det = g00 * g11 - g01 * g01;
        if det.abs() < (tolerance.numerical_floor() * crate::tuned_scale().powi(4)) {
            return None;
        }
        let target = (centre - s.point) * t;
        let (b0, b1) = (su.dot(&target), sv.dot(&target));
        let du = (b0 * g11 - b1 * g01) / det;
        let dv = (b1 * g00 - b0 * g01) / det;
        let p = offset_surface.point_at(u + du, v + dv);
        let start = if offset_is_surface1 {
            (s.u2, s.v2)
        } else {
            (s.u1, s.v1)
        };
        analytic_signed_distance(implicit, &p)
            .or_else(|| projected_signed_distance(implicit, start, &p, tolerance))
    };
    let past = |d: f64| !tolerance.within_linear(d.abs());
    [
        0,
        samples.len() / 4,
        samples.len() / 2,
        3 * samples.len() / 4,
    ]
    .into_iter()
    .any(
        |k| match (probe(&samples[k], 1.0), probe(&samples[k], -0.5)) {
            (Some(inside), Some(outside)) => {
                inside * outside < 0.0 && past(inside) && past(outside)
            }
            _ => false,
        },
    )
}

/// The signed distance from `p` to `surface` near `start`: its foot by
/// Gauss-Newton from `start` (a probe lies within a loop's radius of the
/// sample it left), signed by the surface normal there. `None` when the
/// iteration does not settle.
fn projected_signed_distance(
    surface: &SurfaceGeometry,
    start: (f64, f64),
    p: &crate::geometry::Point3,
    tolerance: &Tolerance,
) -> Option<f64> {
    let (mut u, mut v) = start;
    for _ in 0..16 {
        let r = *p - surface.point_at(u, v);
        let (su, sv) = (surface.partial_u(u, v), surface.partial_v(u, v));
        let (g00, g01, g11) = (su.dot(&su), su.dot(&sv), sv.dot(&sv));
        let det = g00 * g11 - g01 * g01;
        if det.abs() < (tolerance.numerical_floor() * crate::tuned_scale().powi(4)) {
            return None;
        }
        let (b0, b1) = (su.dot(&r), sv.dot(&r));
        let du = (b0 * g11 - b1 * g01) / det;
        let dv = (b1 * g00 - b0 * g01) / det;
        u += du;
        v += dv;
        if (su * du + sv * dv).length() < 1e-3 * tolerance.linear() {
            let n = surface
                .partial_u(u, v)
                .cross(&surface.partial_v(u, v))
                .normalized()?;
            return Some((*p - surface.point_at(u, v)).dot(&n));
        }
    }
    None
}

#[cfg(test)]
#[path = "surface_surface_tangential_tests.rs"]
mod tests;
