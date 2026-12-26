//! Private helpers for face measurement.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// Compute the UV extent of a face's outer loop from its pcurves.
///
/// Returns `Some(((u0, u1), (v0, v1)))` if every half-edge in the outer loop
/// has a pcurve. Handles periodic surfaces (cylinder u, sphere u, torus u/v)
/// by unwrapping consecutive UV samples so a face that crosses the seam is
/// represented as a contiguous range rather than two fragments.
///
/// Returns `None` if any half-edge lacks a pcurve, or where the loop leaps
/// round the chart between two of them: at a pole every longitude is one
/// point, and the leap may go either way round. Unwrapped the short way, a
/// ball less a 3 degree wedge measured as the wedge (PK-1470); the boundary
/// integral reads the way from the face's sense.
pub(crate) fn pcurve_uv_range(brep: &BRep, face: FaceHandle) -> Option<((f64, f64), (f64, f64))> {
    let face_data = brep.faces.get(face)?;
    let surface_on_face = face_data.surface.as_ref()?;
    let (period_u, period_v) =
        popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(
            &surface_on_face.geometry,
        );

    let loop_ = brep.loops.get(face_data.outer_loop)?;
    let start_he = loop_.half_edge;
    if !brep.half_edges.contains_key(start_he) {
        return None;
    }

    const SAMPLES: usize = 16;
    let mut all_u: Vec<f64> = Vec::new();
    let mut all_v: Vec<f64> = Vec::new();

    if !brep.loop_trims_run_on(face, face_data.outer_loop, &Tolerance::default()) {
        return None;
    }
    let mut current = start_he;
    loop {
        let he = &brep.half_edges[current];
        let pcurve = he.pcurve.as_ref()?;
        let (t0, t1) = pcurve.parameter_range();
        for i in 0..=SAMPLES {
            let t = t0 + (t1 - t0) * (i as f64 / SAMPLES as f64);
            let pt = pcurve.point_at(t);
            all_u.push(pt.x);
            all_v.push(pt.y);
        }
        current = he.next;
        if current == start_he {
            break;
        }
    }

    if all_u.is_empty() {
        return None;
    }

    unwrap_periodic(&mut all_u, period_u);
    unwrap_periodic(&mut all_v, period_v);

    let u_min = all_u.iter().cloned().fold(f64::INFINITY, f64::min);
    let u_max = all_u.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let v_min = all_v.iter().cloned().fold(f64::INFINITY, f64::min);
    let v_max = all_v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);

    if !u_min.is_finite() || !u_max.is_finite() || !v_min.is_finite() || !v_max.is_finite() {
        return None;
    }

    // On a fully-closed periodic surface, all boundary UV samples lie on the
    // seam so Δu ≈ 0 after unwrapping; in that case the face spans the full period.
    let u_range = match period_u {
        Some(p) if (u_max - u_min) < 1e-6 * p => (u_min, u_min + p),
        _ => (u_min, u_max),
    };
    let v_range = match period_v {
        Some(p) if (v_max - v_min) < 1e-6 * p => (v_min, v_min + p),
        _ => (v_min, v_max),
    };

    Some((u_range, v_range))
}

/// Returns true when the outer trim loop is the boundary of the supplied UV
/// rectangle, so rectangular native surface integration is trim-equivalent.
/// On a periodic chart a coordinate matches a side modulo the period
/// (pcurves on different branches bound the same rectangle).
pub(crate) fn outer_loop_matches_uv_rectangle(
    brep: &BRep,
    face: FaceHandle,
    ((u0, u1), (v0, v1)): ((f64, f64), (f64, f64)),
) -> bool {
    let Some(face_data) = brep.faces.get(face) else {
        return false;
    };
    let Some(loop_) = brep.loops.get(face_data.outer_loop) else {
        return false;
    };
    let start_he = loop_.half_edge;
    if !brep.half_edges.contains_key(start_he) {
        return false;
    }

    let tol = 1e-8_f64.max((u1 - u0).abs().max((v1 - v0).abs()) * 1e-8);
    let (period_u, period_v) = face_data
        .surface
        .as_ref()
        .map(|s| popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(&s.geometry))
        .unwrap_or((None, None));
    let near = |x: f64, side: f64, period: Option<f64>| {
        let d = x - side;
        let d = match period {
            Some(p) if p > 0.0 => d - p * (d / p).round(),
            _ => d,
        };
        d.abs() <= tol
    };
    let mut on_u_min = false;
    let mut on_u_max = false;
    let mut on_v_min = false;
    let mut on_v_max = false;
    let mut current = start_he;
    loop {
        let he = &brep.half_edges[current];
        let Some(pcurve) = he.pcurve.as_ref() else {
            return false;
        };
        let (t0, t1) = pcurve.parameter_range();
        for i in 0..=8 {
            let t = t0 + (t1 - t0) * (i as f64 / 8.0);
            let uv = pcurve.point_at(t);
            let near_u_min = near(uv.x, u0, period_u);
            let near_u_max = near(uv.x, u1, period_u);
            let near_v_min = near(uv.y, v0, period_v);
            let near_v_max = near(uv.y, v1, period_v);
            if !(near_u_min || near_u_max || near_v_min || near_v_max) {
                return false;
            }
            on_u_min |= near_u_min;
            on_u_max |= near_u_max;
            on_v_min |= near_v_min;
            on_v_max |= near_v_max;
        }
        current = he.next;
        if current == start_he {
            break;
        }
    }

    on_u_min && on_u_max && on_v_min && on_v_max
}

/// Unwrap periodic values in-place so consecutive entries never jump by more
/// than half the period across the seam.
pub(crate) fn unwrap_periodic(values: &mut [f64], period: Option<f64>) {
    let Some(p) = period else { return };
    if p <= 0.0 || values.len() < 2 {
        return;
    }
    let half = p * 0.5;
    for i in 1..values.len() {
        let diff = values[i] - values[i - 1];
        if diff > half {
            values[i] -= p;
        } else if diff < -half {
            values[i] += p;
        }
    }
}
