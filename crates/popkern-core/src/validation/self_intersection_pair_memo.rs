//! Pairs of faces already found apart (PK-1405).
//!
//! The self-intersection scan marches every candidate pair of a body
//! afresh. A boolean carries most of its operands' faces unchanged, and a
//! check of several results of one operand (each operation and policy of
//! a corpus scene) marched the same pairs again for each: a G2 rounded
//! box's corner patches, which touch at vertices and pass the box
//! filters, were a fifth of a scene's wall time and more of its CPU.
//!
//! A pair's verdict reads only the two faces (surface, loops, pcurves,
//! edges and vertices with their tolerances) and the body's tolerance, so
//! a pair whose faces have exactly the same content in the same order has
//! the same verdict. Faces are keyed by a 128-bit hash of that content
//! (`Debug` renders every float exactly); only "apart" verdicts are kept,
//! so a crossing is always marched and reported. A pair found in the
//! memo still counts toward the scan's pair budget, so the pairs a scan
//! considers, and its answers, do not change; only the marching is saved.
//! The memo is per thread and cleared when it outgrows its bound.

use std::cell::RefCell;
use std::fmt::Write;
use std::hash::{DefaultHasher, Hasher};

use popkern_math::hash::FastHashSet as HashSet;

use crate::topology::{BRep, FaceHandle};

/// Entries kept before the memo is cleared.
const CAPACITY: usize = 200_000;

/// A face's content key.
pub(super) type FaceKey = [u64; 2];

/// One pair in the order the scan evaluates it, with what else its
/// verdict reads.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub(super) struct PairKey {
    first: FaceKey,
    second: FaceKey,
    body_tolerance: FaceKey,
    tangential_band_is_clean: bool,
}

thread_local! {
    static APART: RefCell<HashSet<PairKey>> = RefCell::new(HashSet::default());
    static STATS: RefCell<(u64, u64)> = const { RefCell::new((0, 0)) };
}

/// Two independently seeded hashes fed the same text.
struct Fingerprint(DefaultHasher, DefaultHasher);

impl Fingerprint {
    fn new() -> Self {
        let (mut a, mut b) = (DefaultHasher::new(), DefaultHasher::new());
        a.write_u64(0x9e37_79b9_7f4a_7c15);
        b.write_u64(0xc2b2_ae3d_27d4_eb4f);
        Self(a, b)
    }

    fn key(self) -> FaceKey {
        [self.0.finish(), self.1.finish()]
    }
}

impl Write for Fingerprint {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        self.0.write(s.as_bytes());
        self.1.write(s.as_bytes());
        Ok(())
    }
}

/// The content key of `face`: its surface and tolerance, and each loop's
/// fins in order with their pcurves, edges and origin vertices.
pub(super) fn face_key(brep: &BRep, face: FaceHandle) -> Option<FaceKey> {
    let f = brep.faces.get(face)?;
    let mut w = Fingerprint::new();
    write!(w, "{:?}|{:?}|{:?}|", f.surface, f.tolerance, f.role).ok()?;
    for l in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
        let start = brep.loops.get(l)?.half_edge;
        let mut he = start;
        write!(w, "loop|").ok()?;
        for _ in 0..=brep.half_edges.len() {
            let Some(h) = brep.half_edges.get(he) else {
                // An empty loop: its marker alone.
                break;
            };
            let edge = brep.edges.get(h.edge)?;
            let origin = brep.vertices.get(h.origin)?;
            write!(
                w,
                "{:?}|{:?}|{:?}|{:?}|{:?}|",
                h.pcurve, edge.curve, edge.tolerance, origin.position, origin.tolerance
            )
            .ok()?;
            he = h.next;
            if he == start {
                break;
            }
        }
    }
    Some(w.key())
}

impl PairKey {
    /// The key of the pair `first`, `second` (evaluation order) in a
    /// body of `tolerance`.
    pub(super) fn new(
        first: FaceKey,
        second: FaceKey,
        tolerance: &crate::tolerance::Tolerance,
        tangential_band_is_clean: bool,
    ) -> Self {
        let mut w = Fingerprint::new();
        let _ = write!(w, "{tolerance:?}");
        Self {
            first,
            second,
            body_tolerance: w.key(),
            tangential_band_is_clean,
        }
    }
}

/// Whether the pair is known apart (counted as a hit when it is).
pub(super) fn known_apart(key: &PairKey) -> bool {
    let hit = APART.with(|m| m.borrow().contains(key));
    if hit {
        STATS.with(|s| s.borrow_mut().0 += 1);
    }
    hit
}

/// Remember that the pair was marched and found apart.
pub(super) fn record_apart(key: PairKey) {
    APART.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() >= CAPACITY {
            m.clear();
        }
        if m.insert(key) {
            STATS.with(|s| s.borrow_mut().1 += 1);
        }
    });
}

/// This thread's memo counts: pairs answered from it and pairs stored.
pub fn self_intersection_memo_stats() -> (u64, u64) {
    STATS.with(|s| *s.borrow())
}

/// Forget every pair this thread found apart.
pub fn clear_self_intersection_memo() {
    APART.with(|m| m.borrow_mut().clear());
}

#[cfg(test)]
#[path = "self_intersection_pair_memo_tests.rs"]
mod tests;
