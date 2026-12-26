//! Round faces bounded by rings alone (PK-1468).
//!
//! Many writers bound a cylinder's wall by its two rims, or a dome by its
//! one, with no seam between. Such bodies meshed and measured, but what
//! cuts a face reads its loop round the chart: 161 of 196 halvings of
//! imported parts with such a face were declined. Each gets the seam the
//! kernel's own round faces have (`BRep::seam_ring_face`). A face the
//! operator declines, or whose body would not validate, is kept as the file
//! wrote it; every repair and decline is logged.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::step::diagnostics::{DiagnosticLog, Phase};

/// Give every face bounded by rings alone its seam; returns the number
/// repaired.
pub(crate) fn seam_ring_faces(brep: &mut BRep, log: &mut DiagnosticLog) -> usize {
    let faces: Vec<FaceHandle> = brep
        .faces
        .keys()
        .filter(|&f| brep.is_ring_face(f))
        .collect();
    let mut kept = |face: FaceHandle, reason: String| {
        let left = format!("round {face:?} bounded by rings alone kept without a seam: {reason}");
        log.warn(Phase::MapTopology, None, left);
    };
    let sound = |b: &BRep| b.validate().map_err(|e| e.to_string());
    let seam = |b: &mut BRep, face: FaceHandle| {
        b.seam_ring_face(face, &Tolerance::default())
            .map_err(|e| e.to_string())
    };
    // All together first: a part can have hundreds, and each check reads
    // the whole body.
    let mut all = brep.clone();
    let mut declined = Vec::new();
    for &face in &faces {
        if let Err(reason) = seam(&mut all, face) {
            declined.push((face, reason));
        }
    }
    let mut repaired = faces.len() - declined.len();
    if sound(&all).is_ok() {
        *brep = all;
        for (face, reason) in declined {
            kept(face, reason);
        }
    } else {
        repaired = 0;
        for face in faces {
            let mut one = brep.clone();
            match seam(&mut one, face).and_then(|_| sound(&one)) {
                Ok(()) => {
                    *brep = one;
                    repaired += 1;
                }
                Err(reason) => kept(face, reason),
            }
        }
    }
    if repaired > 0 {
        let done = format!("seamed {repaired} round face(s) bounded by rings alone");
        log.warn(Phase::MapTopology, None, done);
    }
    repaired
}
