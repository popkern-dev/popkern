//! Import precision tracking (split from `import.rs`, 500-line cap):
//! every edge and vertex of an imported body is settled by the tolerance
//! policy (tolerant-modeling-foundations T2): an edge takes its measured
//! inconsistency with its fins' images, a vertex the end gaps of its
//! edges within the file's declared precision plus their tubes (PK-639),
//! and the body's precision envelope widens to cover them. Faces carry
//! no tolerance (docs/decisions/2026-12-09-tolerance-ordering.md).

use crate::step::diagnostics::{DiagnosticLog, Phase};
use popkern_core::tolerance::Tolerance;

/// Settle an imported body's tolerances from its measured geometry.
///
/// A measured deviation is a fact about the file, recorded whatever the
/// body's tolerance policy: recording only those above the body's
/// tolerance dropped every deviation a looser file uncertainty admitted,
/// and seam certification then read them as open gaps (measured: OCC's
/// rewrite of offset_bracket declares 2e-3; seven seams certified G0 at
/// the default and "open" at 2e-3). Curve ends off their vertices within
/// `end_gap_allowance` (the file's declared precision) are absorbed by
/// the vertices (a curve end within a vertex's ball is that vertex); a
/// larger gap is a defect (a corrupted coordinate) the validator must
/// see, and is left so.
pub(crate) fn measure_import_deviations(
    brep: &mut popkern_core::topology::BRep,
    end_gap_allowance: f64,
    log: &mut DiagnosticLog,
) {
    use popkern_core::topology::tolerance_policy::Touched;
    // Past the file's precision a deviation within the growth bound is
    // honest (jack_in_the_box's bodies 3.4e-4 off under a tighter declared
    // precision); past the bound a defect of the file (a pcurve wrapped
    // round its chart, 88 off, that no rebuild repairs) is left unstamped
    // for validation to see, never a 132 stamp.
    let touched = Touched {
        gap_allowance: Some(end_gap_allowance),
        past_ceiling: popkern_core::topology::tolerance_policy::PastCeiling::Admit,
        ..Touched::all(brep)
    };
    let report = brep.settle_tolerances(&touched);
    widen_import_precision_envelope(brep, report.largest);
    if report.edges_stamped + report.vertices_stamped > 0 {
        log.warn(
            Phase::Validate,
            None,
            format!(
                "{} edge(s) and {} vertex(es) with measurable inconsistency tracked; import precision envelope {:.2e}",
                report.edges_stamped, report.vertices_stamped, brep.max_imprecision
            ),
        );
    }
}

fn widen_import_precision_envelope(
    brep: &mut popkern_core::topology::BRep,
    max_tracked_deviation: f64,
) {
    if max_tracked_deviation <= brep.max_imprecision {
        return;
    }
    brep.max_imprecision = (max_tracked_deviation * 1.01)
        .max(max_tracked_deviation + Tolerance::default().numerical_floor());
}
