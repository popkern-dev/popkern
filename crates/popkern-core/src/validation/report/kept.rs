//! A body keeps the report of its last check while its content is
//! unchanged.
//!
//! The report is held with a digest of everything a check reads, taken
//! when the check ran; reading it recomputes the digest, and a body whose
//! content changed since (by any route: a journal setter, a raw relink,
//! a tolerance stamp, an Euler operator) answers `None`, not checked.
//! Every field of a body is public and the edit journal sees geometry
//! writes only, so only the content itself proves "unchanged".
//!
//! The digest covers every entity's links, flags, roles, tolerances and
//! geometry (each value's bits, serialized into the hasher:
//! `content_hasher.rs`), the face-use pcurves, the
//! surface-boundary hints, and the body's tolerance, imprecision bound
//! and contract version. It leaves out names and operation labels, which
//! no check reads and which history rewrites after every kernel call.

use super::content_hasher::ContentHasher;
use super::{CheckReport, CheckRequest};
use crate::tolerance::Tolerance;
use crate::topology::BRep;

/// A 128-bit digest of a body's checked content.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ContentDigest([u64; 2]);

/// A report and the content it was made on.
#[derive(Debug, Clone)]
pub(crate) struct KeptReport {
    digest: ContentDigest,
    report: CheckReport,
}

impl BRep {
    /// The digest of everything a check reads (see the module docs).
    pub fn content_digest(&self) -> ContentDigest {
        let mut w = ContentHasher::new();
        write_content(self, &mut w);
        ContentDigest(w.finish())
    }

    /// Check as `request` asks and keep the report on the body, with
    /// the digest of the content it was made on.
    pub fn check_and_keep(&mut self, request: &CheckRequest) -> &CheckReport {
        let report = self.check(request);
        let digest = self.content_digest();
        &self
            .kept_check
            .insert(Box::new(KeptReport { digest, report }))
            .report
    }

    /// The kept report, if the body's content is the content it was
    /// made on; `None` when nothing was checked or the body changed
    /// since (not checked).
    pub fn check_report(&self) -> Option<&CheckReport> {
        let kept = self.kept_check.as_deref()?;
        (kept.digest == self.content_digest()).then_some(&kept.report)
    }

    /// The kept report if it covers `request`'s profile and is current,
    /// else a new check kept in its place.
    pub fn checked(&mut self, request: &CheckRequest) -> &CheckReport {
        // One digest serves both the currency test and the new report:
        // checking does not change the content.
        let digest = self.content_digest();
        let kept = match self.kept_check.take() {
            Some(kept) if kept.digest == digest && kept.report.covers(request.profile) => kept,
            _ => Box::new(KeptReport {
                report: self.check(request),
                digest,
            }),
        };
        &self.kept_check.insert(kept).report
    }
}

fn write_content(b: &BRep, w: &mut ContentHasher) {
    use slotmap::Key;
    // Handles, counts, flags and tolerances are words written directly;
    // geometry goes through the serializer (every value's bits).
    let key = |w: &mut ContentHasher, k: slotmap::KeyData| w.u64(30, k.as_ffi());
    let tol = |w: &mut ContentHasher, t: Option<f64>| w.u64(31, t.map_or(u64::MAX, f64::to_bits));
    w.value(&(
        &Tolerance::default(),
        b.max_imprecision,
        b.tolerance_contract,
    ));
    key(w, b.outside.data());
    w.u64(20, b.vertices.len() as u64);
    for (h, v) in &b.vertices {
        key(w, h.data());
        for c in [v.position.x, v.position.y, v.position.z] {
            w.u64(32, c.to_bits());
        }
        key(w, v.outgoing.data());
        tol(w, v.tolerance);
    }
    w.u64(21, b.half_edges.len() as u64);
    for (h, e) in &b.half_edges {
        for k in [h.data(), e.origin.data(), e.next.data(), e.prev.data()] {
            key(w, k);
        }
        key(w, e.edge.data());
        key(w, e.loop_.data());
        w.value(&e.ring);
        w.value(&e.pcurve);
    }
    w.u64(22, b.edges.len() as u64);
    for (h, e) in &b.edges {
        key(w, h.data());
        key(w, e.half_edge.data());
        w.value(&e.curve);
        tol(w, e.tolerance);
        w.value(&(&e.canonical, &e.role));
    }
    w.u64(23, b.loops.len() as u64);
    for (h, l) in &b.loops {
        key(w, h.data());
        key(w, l.half_edge.data());
        key(w, l.face.data());
        w.u64(33, u64::from(l.vertex.is_some()));
        key(w, l.vertex.map(|v| v.data()).unwrap_or_default());
    }
    w.u64(24, b.faces.len() as u64);
    for (h, f) in &b.faces {
        for k in [h.data(), f.outer_loop.data(), f.back.data(), f.front.data()] {
            key(w, k);
        }
        w.u64(25, f.inner_loops.len() as u64);
        for l in &f.inner_loops {
            key(w, l.data());
        }
        w.value(&f.surface);
        tol(w, f.tolerance);
        w.value(&f.role);
    }
    w.u64(26, b.shells.len() as u64);
    for (h, s) in &b.shells {
        key(w, h.data());
        key(w, s.face.data());
        key(w, s.region.data());
        w.u64(27, s.wire_edges.len() as u64);
        for e in &s.wire_edges {
            key(w, e.data());
        }
        w.u64(33, u64::from(s.acorn.is_some()));
        key(w, s.acorn.map(|v| v.data()).unwrap_or_default());
    }
    w.u64(28, b.regions.len() as u64);
    for (h, r) in &b.regions {
        key(w, h.data());
        w.value(&r.kind);
        key(w, r.shell.data());
    }
    w.value(&b.face_use_pcurves);
    let mut hints: Vec<_> = b.surface_boundary_hints.iter().collect();
    hints.sort_by_key(|(h, _)| **h);
    w.value(&hints);
    let mut declines: Vec<_> = b.surface_boundary_declines.iter().collect();
    declines.sort_by_key(|(h, _)| **h);
    w.value(&declines);
}

#[cfg(test)]
#[path = "kept_tests.rs"]
mod tests;
