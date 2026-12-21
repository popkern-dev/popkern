//! The commercial gates with the G2 bar made absolute per seam, as the
//! blend evidence scales it (FD3 S3).

use popkern_blend::ContinuityGates;
use popkern_core::topology::{BRep, EdgeHandle};

/// `gates` with the G2 bar made absolute for `edge`: the relative bar
/// times the more bent of its faces (a blend beside a flat support is
/// read by the blend), as the blend evidence scales it.
pub fn seam_gates(brep: &BRep, edge: EdgeHandle, gates: &ContinuityGates) -> ContinuityGates {
    let bending = (|| {
        let half_edge = brep.half_edges.get(brep.edges.get(edge)?.half_edge)?;
        let twin = half_edge.mate().and_then(|m| brep.half_edges.get(m))?;
        let face = |l| {
            brep.loops
                .get(l)
                .map(|x: &popkern_core::topology::Loop| x.face)
        };
        let scale = |f| popkern_blend::blend_continuity_evidence::blend_curvature_scale(brep, f);
        Some(scale(face(half_edge.loop_)?).max(scale(face(twin.loop_)?)))
    })()
    .unwrap_or(0.0);
    ContinuityGates {
        g2_curvature: gates.g2_curvature * bending,
        ..*gates
    }
}
