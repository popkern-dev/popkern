//! Whole closed surfaces bounded by no edge (PK-1396).
//!
//! A file may write a whole ball or ring torus as one face bounded by a
//! `VERTEX_LOOP` alone (OCC does, as most writers), so the mapped face has no
//! outer loop at all. It meshed and measured, but nothing that walks a
//! face's loop could read it: every export of such a body declined
//! ("Loop not found"). The face gets the seams its chart needs
//! (`BRep::seam_whole_face`), as the kernel's own sphere has. The repair runs
//! on a copy and commits only when the body validates; every repair and
//! decline is logged.

use popkern_core::topology::{BRep, FaceHandle};

use crate::step::diagnostics::{DiagnosticLog, Phase};

/// Give every edgeless face its seams; returns the number repaired.
pub(crate) fn seam_whole_faces(brep: &mut BRep, log: &mut DiagnosticLog) -> usize {
    let faces: Vec<FaceHandle> = brep
        .faces
        .keys()
        .filter(|&f| brep.is_edgeless_face(f))
        .collect();
    let mut repaired = 0;
    for face in faces {
        let mut candidate = brep.clone();
        let outcome = candidate
            .seam_whole_face(face)
            .map_err(|e| e.to_string())
            .and_then(|_| candidate.validate().map_err(|e| e.to_string()));
        match outcome {
            Ok(()) => {
                *brep = candidate;
                repaired += 1;
            }
            Err(reason) => log.warn(
                Phase::MapTopology,
                None,
                format!("whole closed {face:?} bounded by no edge kept without seams: {reason}"),
            ),
        }
    }
    if repaired > 0 {
        log.warn(
            Phase::MapTopology,
            None,
            format!("seamed {repaired} whole closed face(s) bounded by no edge"),
        );
    }
    repaired
}
