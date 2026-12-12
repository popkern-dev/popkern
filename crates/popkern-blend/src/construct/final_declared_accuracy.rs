//! Final declared-accuracy pass (PK-177).
//!
//! After every geometry author has run, an edge can carry a small
//! honest residual to its adjacent surfaces that no refit can reduce
//! (surface sampling density, independently fitted strip halves,
//! settled endpoints). Recording it as the edge's tolerance is the
//! honest accuracy declaration the serving gate and the STEP export
//! judge coherence at. The tolerance policy measures and stamps every
//! edge (the one measure; tolerant-modeling-foundations T4): the old
//! record-only-below gate (6.6e-5) and cap (9.9e-5) are gone. Past the
//! model's imprecision ceiling a blend's residual is admitted (stamped,
//! the ceiling raised) within [`BLEND_GROWTH_PER_CEILING`] times the
//! ceiling, the reach validation's 10x band once gave a stamp at the
//! ceiling, now declared honestly instead of hidden (a conic cube corner's
//! edge 1.4e-4 off its face serves). Past it the edge is left unstamped
//! for the typed gates and the blend declines, handing its input back. The
//! boolean's relative bound (3e-3 of the diagonal) is not a blend's: a
//! blend's misfit is its own fit failing, and under it a pyramid's eight
//! rounds served 1.7e-3 to 9.7e-3 off their faces and 7% short of the true
//! volume (brep-bench fillet/rectangular-pyramid-all-edges, refused
//! before). Neither the diagonal nor the radius separates the two (8e-5
//! and 7.8e-5 of the diagonal; 1.4e-3 and 1.1e-3 of the radius). The
//! policy's stamp covers check 9's samples (a curve's distance to a surface
//! is at most its distance to the fin image on it).

use popkern_core::topology::BRep;
use popkern_core::topology::tolerance_policy::{PastCeiling, Touched};

/// How far past the imprecision ceiling a blend's residual is admitted,
/// in ceilings (see the module docs).
pub(crate) const BLEND_GROWTH_PER_CEILING: f64 = 10.0;

/// Settle every edge's tolerance from its measured inconsistency.
/// Returns how many edges' stamps grew.
pub(crate) fn record_final_declared_accuracy(brep: &mut BRep) -> usize {
    let touched = Touched {
        edges: brep.edges.keys().collect(),
        past_ceiling: PastCeiling::Admit,
        growth_bound: Some(BLEND_GROWTH_PER_CEILING * brep.max_imprecision),
        ..Touched::default()
    };
    let report = brep.settle_tolerances(&touched);
    if popkern_core::trace::trace_enabled("edge-reconcile") {
        eprintln!(
            "[declared-accuracy] raised {} edge(s), largest {:.3e}, ceiling raised {:?}",
            report.raised_edges.len(),
            report.largest,
            report.ceiling_raised
        );
    }
    report.raised_edges.len()
}
