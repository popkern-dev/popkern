//! Final declared-accuracy pass (PK-177).
//!
//! After every geometry author has run, an edge can carry a small
//! honest residual to its adjacent surfaces that no refit can reduce
//! (surface sampling density, independently fitted strip halves,
//! settled endpoints). Recording it as the edge's tolerance is the
//! honest accuracy declaration the serving gate and the STEP export
//! judge coherence at. The tolerance policy measures and stamps every
//! edge (the one measure; tolerant-modeling-foundations T4): the old
//! record-only-below gate (6.6e-5) and cap (9.9e-5), which left
//! residuals between them and the 1e-4 ceiling unrecorded, are gone. A
//! residual past the ceiling within the relative growth bound is honest
//! growth (a conic corner's edge 1.4e-4 off its face, once stamped 4.3e-5
//! and hidden by the 10x band); past the bound a defect left exposed for
//! the typed gates (`PastCeiling::Admit`), never a band to legitimise. The policy's stamp covers check 9's samples (a curve's
//! distance to a surface is at most its distance to the fin image on it).

use popkern_core::topology::BRep;
use popkern_core::topology::tolerance_policy::{PastCeiling, Touched};

/// Settle every edge's tolerance from its measured inconsistency.
/// Returns how many edges' stamps grew.
pub(crate) fn record_final_declared_accuracy(brep: &mut BRep) -> usize {
    let touched = Touched {
        edges: brep.edges.keys().collect(),
        past_ceiling: PastCeiling::Admit,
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
