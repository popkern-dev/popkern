//! Proofs that two windowed faces stand apart, for the contact searches
//! (PK-1402): most pairs whose boxes meet share no contact, and proving it
//! costs far less than a search that finds none.

use super::self_intersection_pair_gate::{pair_clearly_separated, sample_aabb};
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// A window of a surface's parameters.
type Window = ((f64, f64), (f64, f64));

impl crate::topology::BRep {
    /// Whether faces `f` and `g` are proved to stand farther apart than any
    /// contact, each over its trim's window: no edge of one need be walked
    /// against the other. Their boxes meet for hundreds of pairs of a
    /// body's small faces, and a box with G2 rounds glued at one touch spent
    /// 55 s walking them (PK-1402). `false` where it cannot be proved.
    pub fn faces_apart(
        &self,
        f: crate::topology::FaceHandle,
        g: crate::topology::FaceHandle,
    ) -> bool {
        let of = |h| Some(&self.faces.get(h)?.surface.as_ref()?.geometry);
        let (Some(sf), Some(sg), Some(wf), Some(wg)) = (
            of(f),
            of(g),
            self.face_trim_uv_window(f),
            self.face_trim_uv_window(g),
        ) else {
            return false;
        };
        // The window is sampled along the trim: padded, it holds the face.
        let padded = |(lo, hi): (f64, f64)| {
            let pad = WINDOW_PAD * (hi - lo);
            (lo - pad, hi + pad)
        };
        let (wf, wg) = ((padded(wf.0), padded(wf.1)), (padded(wg.0), padded(wg.1)));
        let clearance = CONTACT_CLEARANCE * Tolerance::default().linear_reach();
        pair_clearly_separated(sf, wf.0, wf.1, sg, wg.0, wg.1, clearance)
    }
}

/// Share of a sampled trim window's width it is grown by on either side.
const WINDOW_PAD: f64 = 0.05;

/// Linear reaches past which two faces share no contact: one each for their
/// edges' tubes and the detection's own, twice over.
const CONTACT_CLEARANCE: f64 = 4.0;

/// [`pair_clearly_separated`] of two surfaces over finite windows.
pub(crate) fn windows_apart(
    (s1, w1): (&SurfaceGeometry, Window),
    (s2, w2): (&SurfaceGeometry, Window),
    clearance: f64,
) -> bool {
    let finite = |w: Window| [w.0.0, w.0.1, w.1.0, w.1.1].iter().all(|x| x.is_finite());
    finite(w1) && finite(w2) && pair_clearly_separated(s1, w1.0, w1.1, s2, w2.0, w2.1, clearance)
}

/// A box holding `s` over `w`, read patch by patch, each grown by its widest
/// sample gap. `None` for an unbounded window.
pub(crate) fn window_box(s: &SurfaceGeometry, w: Window) -> Option<Aabb> {
    if ![w.0.0, w.0.1, w.1.0, w.1.1].iter().all(|x| x.is_finite()) {
        return None;
    }
    let cut = |(lo, hi): (f64, f64), k: usize| lo + (hi - lo) * k as f64 / BOX_PATCHES as f64;
    let mut corners = Vec::with_capacity(2 * BOX_PATCHES * BOX_PATCHES);
    for i in 0..BOX_PATCHES {
        for j in 0..BOX_PATCHES {
            let part = (
                (cut(w.0, i), cut(w.0, i + 1)),
                (cut(w.1, j), cut(w.1, j + 1)),
            );
            let b = sample_aabb(s, part)?;
            corners.extend([b.min, b.max]);
        }
    }
    Aabb::from_points(&corners)
}

/// Patches per direction [`window_box`] reads.
const BOX_PATCHES: usize = 4;

#[cfg(test)]
#[path = "windows_apart_tests.rs"]
mod tests;
