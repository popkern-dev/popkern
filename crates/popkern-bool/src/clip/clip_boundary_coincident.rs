//! A closed record's stretch lying along a face's boundary edge within
//! the linear reach (PK-1311).
//!
//! Where a record meets a boundary edge at a shallow angle, the stretch
//! between two of its junctions with that edge may stay within the
//! linear tolerance of it the whole way: a lens between record and edge
//! thinner than the resolution. Scene 1513 (two cylinders crossing
//! tangentially at a thousandth, A's top rim 4.3e-5 from the crossing):
//! B's wall meets A's top cap in a closed curve running 7.9e-7 inside
//! the rim between the two points where the rim pierces B's wall. The
//! cap's clip reads that lens as outside and drops the record, rightly
//! for the cap, which has no sliver there; but the records of the two
//! walls end at those pierce points on B's wall too, and with nothing
//! joining them there B's walk took them for grazes and dropped them,
//! so A's wall and B's wall disagreed on their shared records and both
//! classifiers declined.
//!
//! At the resolution that stretch is the boundary edge, and it lies on
//! the other face: it is kept as a window between the two junctions,
//! whichever side of the edge the lens bulges. The junctions are not
//! read off the edge × surface solve, which sees the whole stretch as
//! one graze (it found one root of 1513's two): the record's stretch
//! within the reach of the edge is found by sampling, and its ends are
//! the sign changes of the edge's signed distance to the other surface
//! between the stretch's ends, bisected, where the records crossing the
//! edge end. An edge lying flush on the other surface past the stretch
//! is the flush path's, not this one's. The assembler and the complex
//! unify it with the edge it runs along (a record running along an
//! edge an operand already has is one edge), so the face whose boundary
//! it rides gains no sliver, and the other face is split along it.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::curve::{CurveEval, closest_point_in_window};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::clip_endpoint_far::project_onto_curve_dense;

/// Samples over the closed record when finding its stretches along an
/// edge.
const RECORD_SAMPLES: usize = 256;

/// The stretches of the closed `curve` lying within the linear reach of
/// one of `face_x`'s boundary edges, between the triple points (the
/// edge's two faces and `other_face`'s surface) at their ends, as
/// windows of the record's parameter (a stretch across the closure runs
/// past `t_max`), with the junction points bounding them. `None` when
/// the record is open or no stretch rides an edge.
#[allow(clippy::type_complexity)]
pub(super) fn boundary_coincident_windows(
    brep_x: &BRep,
    face_x: FaceHandle,
    other_brep: &BRep,
    other_face: FaceHandle,
    curve: &CurveOnSurface,
) -> Option<(Vec<(f64, f64)>, Vec<(f64, Point3)>)> {
    if !curve.is_closed {
        return None;
    }
    let other = &other_brep.faces.get(other_face)?.surface.as_ref()?.geometry;
    let linear = Tolerance::default()
        .linear()
        .max(Tolerance::default().linear());
    let tolerance = popkern_core::tolerance::Tolerance::default().with_linear(linear);
    let reach = tolerance.linear_reach();
    let (t_min, t_max) = curve.curve_3d.parameter_range();
    let period = t_max - t_min;
    let at = |k: usize| t_min + period * k as f64 / RECORD_SAMPLES as f64;
    let samples: Vec<Point3> = (0..RECORD_SAMPLES)
        .map(|k| curve.curve_3d.point_at(at(k)))
        .collect();
    let mut windows = Vec::new();
    let mut points = Vec::new();
    for eh in crate::clip_endpoint_refine::trim_boundary_edges(brep_x, face_x) {
        let Some(c) = brep_x.edges.get(eh).and_then(|e| e.curve.as_ref()) else {
            continue;
        };
        let near = |q: &Point3| {
            let s = closest_point_in_window(&c.geometry, q, c.t_start, c.t_end);
            c.geometry.point_at(s).distance_to(q) <= reach
        };
        let on: Vec<bool> = samples.iter().map(near).collect();
        // Riding the edge everywhere is the closed-rim business of the
        // tuned clip; nowhere, nothing to keep.
        let Some(off) = on.iter().position(|&b| !b) else {
            continue;
        };
        // Runs of samples along the edge, read round the closure from
        // a sample off it.
        let mut k = 0;
        while k < RECORD_SAMPLES {
            let i = (off + k) % RECORD_SAMPLES;
            if !on[i] {
                k += 1;
                continue;
            }
            let start = off + k;
            while k < RECORD_SAMPLES && on[(off + k) % RECORD_SAMPLES] {
                k += 1;
            }
            let end = off + k - 1;
            // The junctions are where the edge crosses the other
            // surface: sign changes of its signed distance along the
            // edge between the run's ends (the first and the last),
            // bisected. A triple-point Newton is no use here: the three
            // surfaces agree within the tolerance over the whole
            // stretch, and it stalled in the middle of it (1513).
            let foot = |idx: usize| {
                closest_point_in_window(
                    &c.geometry,
                    &samples[idx % RECORD_SAMPLES],
                    c.t_start,
                    c.t_end,
                )
            };
            // A crossing junction only: just past the stretch, where the
            // record has left the edge, the edge has left the other
            // surface too. An edge lying flush on the other surface (a
            // box face on a partial cylinder's rim) stays on it past the
            // stretch, and that coincidence is the flush path's.
            let leaves = |idx: usize| {
                let q = c.geometry.point_at(foot(idx));
                other
                    .closest_point(&q)
                    .is_some_and(|(u, v)| other.point_at(u, v).distance_to(&q) > reach)
            };
            if !leaves(start + RECORD_SAMPLES - 1) || !leaves(end + 1) {
                continue;
            }
            let (s0, s1) = (foot(start), foot(end));
            // On a closed edge the stretch may straddle its parameter
            // ends: read it the short way, across them.
            let (e0, e1) = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
            let closed = c
                .geometry
                .point_at(e0)
                .distance_to(&c.geometry.point_at(e1))
                <= reach;
            let segments = if closed && (s1 - s0).abs() > 0.5 * (e1 - e0) {
                let (lo, hi) = (s0.min(s1), s0.max(s1));
                vec![(hi, e1), (e0, lo)]
            } else {
                vec![(s0, s1)]
            };
            let Some((r0, r1)) = edge_crossings(&c.geometry, other, &segments) else {
                continue;
            };
            let junction = |s: f64| -> Option<(f64, Point3)> {
                let p = c.geometry.point_at(s);
                let t = project_onto_curve_dense(&curve.curve_3d, &p)?;
                (curve.curve_3d.point_at(t).distance_to(&p) <= reach).then_some((t, p))
            };
            let (Some((t0, p0)), Some((t1, p1))) = (junction(r0), junction(r1)) else {
                continue;
            };
            // Read the window the run's way round the closure.
            let mid = at(((start + end) / 2) % RECORD_SAMPLES);
            let unwrap = |t: f64| {
                let mut t = t;
                while t < mid - 0.5 * period {
                    t += period;
                }
                while t > mid + 0.5 * period {
                    t -= period;
                }
                t
            };
            let (mut w0, mut w1) = (unwrap(t0), unwrap(t1));
            let (mut p0, mut p1) = (p0, p1);
            if w1 < w0 {
                std::mem::swap(&mut w0, &mut w1);
                std::mem::swap(&mut p0, &mut p1);
            }
            if w1 - w0 <= f64::EPSILON * period.abs() {
                continue;
            }
            if w0 < t_min {
                w0 += period;
                w1 += period;
            }
            windows.push((w0, w1));
            points.push((w0, p0));
            points.push((w1, p1));
        }
    }
    (!windows.is_empty()).then_some((windows, points))
}

/// Steps along the edge between a stretch's ends when looking for its
/// crossings of the other surface.
const EDGE_STEPS: usize = 64;

/// The first and last parameters along `segments` (read in order)
/// where `edge` crosses `surface` (its signed distance changes sign),
/// bisected; `None` with fewer than two.
fn edge_crossings(
    edge: &CurveGeometry,
    surface: &SurfaceGeometry,
    segments: &[(f64, f64)],
) -> Option<(f64, f64)> {
    let signed = |s: f64| -> Option<f64> {
        let p = edge.point_at(s);
        let (u, v) = surface.closest_point(&p)?;
        let n = surface.partial_u(u, v).cross(&surface.partial_v(u, v));
        Some((p - surface.point_at(u, v)).dot(&n))
    };
    let mut roots = Vec::new();
    for &(s0, s1) in segments {
        let step = |k: usize| s0 + (s1 - s0) * k as f64 / EDGE_STEPS as f64;
        let mut prev = (step(0), signed(step(0))?);
        for k in 1..=EDGE_STEPS {
            let s = step(k);
            let f = signed(s)?;
            if (prev.1 < 0.0) != (f < 0.0) {
                let (mut lo, mut hi, mut flo) = (prev.0, s, prev.1);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    let fm = signed(mid)?;
                    if (fm < 0.0) == (flo < 0.0) {
                        lo = mid;
                        flo = fm;
                    } else {
                        hi = mid;
                    }
                }
                roots.push(0.5 * (lo + hi));
            }
            prev = (s, f);
        }
    }
    (roots.len() >= 2).then(|| (roots[0], roots[roots.len() - 1]))
}
