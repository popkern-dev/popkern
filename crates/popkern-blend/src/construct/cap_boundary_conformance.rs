//! A blend's fitted caps meet their edges at the resolution (FD3 S3,
//! docs/architecture/fixed-resolution.md).
//!
//! A corner cap is a Gregory patch (or a fitted NURBS) whose boundary
//! approximates the strip's boundary arc, one Bezier per side: at unit
//! scale it misses the edge by 1e-7 to 1e-4, which the kernel's 1e-8
//! resolution reads as an inconsistency (the strip holds the edge to
//! 1e-16). A side within half the blend's growth bound is a tolerant
//! edge, stamped; each side past it, of a face the blend made, is
//! refitted onto its edges
//! (`BRep::conform_face_boundaries`) before the declared-accuracy pass
//! settles the stamps: what remains for the stamps is the refit's own
//! tenth of a tolerance. Faces the blend left as they were are not
//! touched; analytic faces never are. A side the refit cannot bring
//! within the tolerance stays as it was, for the stamps and the gates.

use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::topology::BRep;

use super::untouched_faces::untouched_faces;
use crate::types::ConformedCap;

/// Refit the boundaries of every fitted face of `served` the blend made
/// or changed (`source` is its input). Returns each face refitted, with
/// its constructed surface and the edges conformed.
pub(crate) fn conform_caps(source: &BRep, served: &mut BRep) -> Vec<ConformedCap> {
    if !enabled(Mechanism::CapBoundaryConformance) {
        return Vec::new();
    }
    // A side missing its edge by less than half the blend's growth bound
    // is a tolerant edge the declared-accuracy pass stamps (the other
    // half left for the stamp's other readings); only a side past it,
    // which would decline, is refitted.
    let allowance =
        0.5 * super::final_declared_accuracy::BLEND_GROWTH_PER_CEILING * served.max_imprecision;
    let kept = untouched_faces(source, served);
    let fitted: Vec<_> = served
        .faces
        .iter()
        .filter(|(h, f)| {
            !kept.contains(h)
                && matches!(
                    f.surface.as_ref().map(|s| &s.geometry),
                    Some(SurfaceGeometry::Gregory(_) | SurfaceGeometry::Nurbs(_))
                )
        })
        .map(|(h, _)| h)
        .collect();
    fitted
        .into_iter()
        .filter_map(|face| {
            let constructed = served.faces.get(face)?.surface.as_ref()?.geometry.clone();
            let edges = served.conform_face_boundaries(face, allowance);
            (!edges.is_empty()).then_some(ConformedCap {
                face,
                constructed,
                edges,
            })
        })
        .collect()
}

/// Give every edge of a face the blend made or changed the exact
/// iso-curve its faces hold it on, where its sampled curve strays
/// (`BRep::adopt_exact_iso_curves`). Returns the edges adopted.
pub(crate) fn adopt_iso_edges(
    source: &BRep,
    served: &mut BRep,
) -> Vec<popkern_core::topology::EdgeHandle> {
    if !enabled(Mechanism::ExactIsoEdges) {
        return Vec::new();
    }
    let kept = untouched_faces(source, served);
    let mut edges: Vec<_> = served
        .half_edges
        .values()
        .filter(|he| {
            served
                .loops
                .get(he.loop_)
                .is_some_and(|l| !kept.contains(&l.face))
        })
        .map(|he| he.edge)
        .collect();
    edges.sort();
    edges.dedup();
    served.adopt_exact_iso_curves(&edges)
}

/// The blend's edges and fitted caps brought to the resolution: exact
/// iso-curves adopted first ([`adopt_iso_edges`]), then caps refitted
/// onto their edges ([`conform_caps`]), recorded on the repair report.
pub(crate) fn meet_edges(source: &BRep, applied: &mut super::ApplyBlendResult) {
    adopt_iso_edges(source, &mut applied.brep);
    applied.repair_report.conformed_caps = conform_caps(source, &mut applied.brep);
}

/// [`meet_edges`], then the declared-accuracy pass settles every edge's
/// stamp (`final_declared_accuracy`): the edges and caps meet at the
/// resolution before the stamps are settled (FD3 S3). Returns how many
/// stamps grew.
pub(crate) fn meet_edges_then_settle(
    source: &BRep,
    applied: &mut super::ApplyBlendResult,
) -> usize {
    meet_edges(source, applied);
    super::final_declared_accuracy::record_final_declared_accuracy(&mut applied.brep)
}
