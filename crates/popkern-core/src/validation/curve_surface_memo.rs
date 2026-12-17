//! Edge-on-face pairings already found on their surface (FD2 S3).
//!
//! Check 9 measures each edge against each adjacent face's surface.
//! Every kernel entry point now checks the bodies it returns with the
//! serving profile, and a boolean carries most of its operands' edges
//! unchanged, so the same pairings were measured again on every result
//! (the slotted disc's 64th cut cost 1.97x its first, past the 1.8 gate).
//! A pairing's verdict reads only its edge curve and window, the band it
//! is held to, and the surface, so the same content has the same
//! verdict: pairings are keyed by a 128-bit digest of exactly that
//! (`ContentHasher`, every value's bits). Only "on the surface" is
//! remembered, so a deviation is always measured and reported. The memo
//! is per thread and cleared when it outgrows its bound, as the
//! self-intersection pair memo (PK-1405) is.

use std::cell::RefCell;

use popkern_math::hash::FastHashSet as HashSet;

use crate::geometry::curve::CurveOnEdge;
use crate::geometry::surface::SurfaceGeometry;
use crate::validation::report::content_hasher::ContentHasher;

/// Entries kept before the memo is cleared.
const CAPACITY: usize = 200_000;

/// The content key of one edge-on-face pairing.
pub(super) type PairingKey = [u64; 2];

thread_local! {
    static ON_SURFACE: RefCell<HashSet<PairingKey>> = RefCell::new(HashSet::default());
    static STATS: RefCell<(u64, u64)> = const { RefCell::new((0, 0)) };
}

/// The digest of a surface, for [`pairing_key`]; a check run digests
/// each face's surface once ([`SurfaceDigests`]).
pub(super) fn surface_digest(surface: &SurfaceGeometry) -> [u64; 2] {
    let mut h = ContentHasher::new();
    h.value(surface);
    h.finish()
}

/// Each face's surface digest, computed once per check run.
pub(super) type SurfaceDigests =
    popkern_math::hash::FastHashMap<crate::topology::FaceHandle, [u64; 2]>;

/// The digest of an edge's curve and window, for [`pairing_key`]; an
/// edge's curve is digested once for both its sides.
pub(super) fn curve_digest(curve: &CurveOnEdge) -> [u64; 2] {
    let mut h = ContentHasher::new();
    h.value(&curve.geometry);
    h.value(&(curve.t_start, curve.t_end));
    h.finish()
}

/// The key of the curve digested as `curve` held to `band` against the
/// surface digested as `surface`.
pub(super) fn pairing_key(curve: [u64; 2], band: f64, surface: [u64; 2]) -> PairingKey {
    let mut h = ContentHasher::new();
    h.value(&(curve, band, surface));
    h.finish()
}

/// Whether the pairing is known on its surface (counted when it is).
pub(super) fn known_on_surface(key: &PairingKey) -> bool {
    let hit = ON_SURFACE.with(|m| m.borrow().contains(key));
    if hit {
        STATS.with(|s| s.borrow_mut().0 += 1);
    }
    hit
}

/// Remember that the pairing was measured on its surface.
pub(super) fn record_on_surface(key: PairingKey) {
    ON_SURFACE.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() >= CAPACITY {
            m.clear();
        }
        if m.insert(key) {
            STATS.with(|s| s.borrow_mut().1 += 1);
        }
    });
}

/// This thread's memo counts: pairings answered from it and stored.
pub fn curve_surface_memo_stats() -> (u64, u64) {
    STATS.with(|s| *s.borrow())
}

/// Forget every pairing this thread found on its surface.
pub fn clear_curve_surface_memo() {
    ON_SURFACE.with(|m| m.borrow_mut().clear());
}
