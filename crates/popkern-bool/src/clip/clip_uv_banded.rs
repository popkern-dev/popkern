//! Containment decided away from a face's uv boundary, against its
//! boundary sampled densely (split out of `clip_uv.rs` for the 500-line
//! ratchet).

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// Containment of `q` decided away from the face's uv boundary: `None`
/// when `q` lies within `band` of the boundary (an on-boundary verdict
/// is a coin flip), else the dense inside test.
pub(super) fn banded_inside(
    brep: &BRep,
    face: FaceHandle,
    q: popkern_core::geometry::Point3,
    band: super::clip_uv_band::UvBand,
) -> Option<bool> {
    let boundary_ring = crate::clip::face_uv_boundary(brep, face);
    let mut best = f64::INFINITY;
    for (_, pc) in boundary_ring.iter().flatten() {
        let (a, b) = pc.parameter_range();
        if !(a.is_finite() && b.is_finite()) {
            continue;
        }
        for i in 0..=64 {
            let t = a + (b - a) * i as f64 / 64.0;
            let s = pc.point_at(t);
            best = best.min(band.gap((s.x, s.y), (q.x, q.y)));
        }
    }
    if best < band.length {
        return None;
    }
    Some(
        crate::split_inner_loop::point_inside_face_region_uv_with_density(
            brep,
            face,
            q,
            &Tolerance::default(),
            64,
        ),
    )
}

/// [`banded_inside`] with the gap read in space to the boundary's chords
/// rather than its samples: a point on an edge between two samples
/// stands up to half a sample step from both, past the band, and the
/// sampled reading calls it inside. The sampled reading stays for its
/// callers until they move (PK-1300: two tangent-crossing pins decline
/// with the chord gap there).
pub(super) fn banded_inside_by_chords(
    brep: &BRep,
    face: FaceHandle,
    q: popkern_core::geometry::Point3,
    band: super::clip_uv_band::UvBand,
) -> Option<bool> {
    let at = band.in_space(q.x, q.y);
    let mut best = f64::INFINITY;
    for (_, pc) in crate::clip::face_uv_boundary(brep, face).iter().flatten() {
        let (a, b) = pc.parameter_range();
        if !(a.is_finite() && b.is_finite()) {
            continue;
        }
        let mut prev: Option<(f64, f64)> = None;
        for i in 0..=64 {
            let s = pc.point_at(a + (b - a) * i as f64 / 64.0);
            let cur = band.in_space(s.x, s.y);
            if let Some(p) = prev {
                best = best.min(segment_gap(at, p, cur));
            }
            prev = Some(cur);
        }
    }
    if best < band.length {
        return None;
    }
    Some(
        crate::split_inner_loop::point_inside_face_region_uv_with_density(
            brep,
            face,
            q,
            &Tolerance::default(),
            64,
        ),
    )
}

/// The distance from `p` to the segment `a`–`b` (points in space).
fn segment_gap(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let s = if len2 > 0.0 {
        (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (ex, ey) = (p.0 - a.0 - s * dx, p.1 - a.1 - s * dy);
    (ex * ex + ey * ey).sqrt()
}
