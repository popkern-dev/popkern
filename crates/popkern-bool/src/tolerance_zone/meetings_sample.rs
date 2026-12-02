//! Stations of a record curve for the meeting search (split from
//! `meetings.rs` under the file-size cap).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::topology::{BRep, FaceHandle};

use super::meetings::SAMPLES;

/// `c`'s stations `pc`, or, where its chord exceeds the extent of the
/// other curve's stations `other`, stations at the full count over the
/// stretch of `c` whose stations lie within a chord and `radius` of the
/// other's box (one run, not across `c`'s own ends; else `pc`).
pub(super) fn near_other(
    c: &dyn CurveEval,
    pc: &[(f64, Point3)],
    other: &[(f64, Point3)],
    radius: f64,
) -> Vec<(f64, Point3)> {
    let chord = pc
        .windows(2)
        .map(|w| w[0].1.distance_to(&w[1].1))
        .fold(0.0_f64, f64::max);
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (_, q) in other {
        for (k, v) in [q.x, q.y, q.z].into_iter().enumerate() {
            lo[k] = lo[k].min(v);
            hi[k] = hi[k].max(v);
        }
    }
    let extent = (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt();
    if chord <= extent {
        return pc.to_vec();
    }
    let grow = chord + radius;
    let near: Vec<usize> = pc
        .iter()
        .enumerate()
        .filter(|(_, (_, p))| {
            [p.x, p.y, p.z]
                .into_iter()
                .enumerate()
                .all(|(k, v)| v >= lo[k] - grow && v <= hi[k] + grow)
        })
        .map(|(k, _)| k)
        .collect();
    let (Some(&first), Some(&last)) = (near.first(), near.last()) else {
        return pc.to_vec();
    };
    if last - first + 1 != near.len() || (first == 0 && last == pc.len() - 1) {
        return pc.to_vec();
    }
    let a = pc[first.saturating_sub(1)].0;
    let b = pc[(last + 1).min(pc.len() - 1)].0;
    sample_between(c, a, b)
}

pub(super) fn sample(c: &dyn CurveEval) -> Vec<(f64, Point3)> {
    let (a, b) = c.parameter_range();
    sample_between(c, a, b)
}

/// `SAMPLES` stations of `c` over `[a, b]`.
pub(super) fn sample_between(c: &dyn CurveEval, a: f64, b: f64) -> Vec<(f64, Point3)> {
    (0..=SAMPLES)
        .map(|k| {
            let s = a + (b - a) * k as f64 / SAMPLES as f64;
            (s, c.point_at(s))
        })
        .collect()
}

/// Whether the two polylines' boxes, grown by their chords and the
/// radius, overlap.
pub(super) fn boxes_meet(p: &[(f64, Point3)], q: &[(f64, Point3)], radius: f64) -> bool {
    let bounds = |pts: &[(f64, Point3)]| {
        let chord = pts
            .windows(2)
            .map(|w| w[0].1.distance_to(&w[1].1))
            .fold(0.0_f64, f64::max);
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (_, x) in pts {
            for (k, v) in [x.x, x.y, x.z].into_iter().enumerate() {
                lo[k] = lo[k].min(v - chord);
                hi[k] = hi[k].max(v + chord);
            }
        }
        (lo, hi)
    };
    let ((pl, ph), (ql, qh)) = (bounds(p), bounds(q));
    (0..3).all(|k| pl[k] <= qh[k] + radius && ql[k] <= ph[k] + radius)
}

/// A face's tolerance, the model's linear where it has none.
pub(super) fn face_tol(brep: &BRep, face: FaceHandle, linear: f64) -> f64 {
    brep.faces
        .get(face)
        .and_then(|f| f.tolerance)
        .unwrap_or(linear)
}
