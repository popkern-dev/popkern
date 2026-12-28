//! Serving a boolean's fragment selection from the cell complex
//! (PK-976).

use crate::merge::graph::Operand;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;

use super::model::CellComplex;
use super::pipeline::{ComplexDecline, ComplexInput, classify_with_complex};
use super::split_plan::{SplitPlan, split_plan};
use crate::error::{
    BoolDiagnostics, BoolError, BoolOperation, ComplexFault, ContactKind, MergeFault,
    NonManifoldContact, Stage,
};
use crate::merge::fragment_classify::FragmentSelection;

popkern_core::ladder! {
    /// Which classifier decides a boolean's fragments.
    pub(crate) enum SelectionRung: "boolean selection" {
        /// Region membership in the merged cell complex.
        Complex => "cell complex",
        /// The complex, a non-manifold boundary split into manifold
        /// pieces by its split plan: the answer to a non-manifold verdict
        /// under a policy that serves one.
        ComplexSplit => "cell complex, split into bodies",
        /// Per-fragment point classification, where the complex declines
        /// (never after its verdict, nor after a body of its that does
        /// not stand, nor on a cut with a curve in one face only: of 44
        /// such cuts it served three, all wrong, PK-1428).
        Cellular => "cellular classifier",
    }
}

impl SelectionRung {
    /// The order a boolean climbs. Only a test turning
    /// `Mechanism::ComplexPrimary` off, to compare the two classifiers on
    /// one cut, has the cellular classifier first.
    pub(crate) fn order() -> &'static [SelectionRung] {
        use popkern_core::mechanism::{Mechanism, enabled};
        const CELLULAR_FIRST: [SelectionRung; 3] = [
            SelectionRung::Cellular,
            SelectionRung::Complex,
            SelectionRung::ComplexSplit,
        ];
        if enabled(Mechanism::ComplexPrimary) {
            &SelectionRung::ALL
        } else {
            &CELLULAR_FIRST
        }
    }
}

/// A point on an edge of the complex: its curve's midpoint, else the
/// chord's.
pub(super) fn edge_point(c: &CellComplex, edge: usize) -> Point3 {
    let e = &c.edges[edge];
    match &e.curve {
        Some(cv) => cv.geometry.point_at(0.5 * (cv.t_start + cv.t_end)),
        None => {
            let (a, b) = (
                c.vertices[e.start.index()].position,
                c.vertices[e.end.index()].position,
            );
            a + (b - a) * 0.5
        }
    }
}

fn failure(error: BoolError, message: String) -> BoolDiagnostics {
    let mut diag = BoolDiagnostics {
        error: Some(error),
        failed_stage: Some(Stage::Merge),
        ..Default::default()
    };
    diag.add(crate::error::DiagnosticEntry {
        severity: crate::error::Severity::Error,
        phase: Stage::Merge,
        message,
        entities: Vec::new(),
        measured_value: None,
        location: None,
        remediation: None,
    });
    diag
}

/// Whether the complex's selections reverse operand B against its own
/// orientation, so a scoped union carries B's far faces reversed with
/// its kept fragments (PK-916). Only a union carries B's far faces, and
/// there every kept B fragment of A's result component flips when B's
/// folded sense disagrees with A's convention. A mixed selection (a
/// disjoint B component keeping its own sense) reads false: the carry
/// then disagrees with some kept face, the scoped assembly declines,
/// and the merge reruns unscoped.
pub(crate) fn b_reversed(
    fragments: &[crate::merge::walk::Fragment],
    selections: &[FragmentSelection],
    op: BoolOperation,
) -> bool {
    let mut kept_b = fragments
        .iter()
        .zip(selections)
        .filter(|(f, s)| s.keep && f.face.operand == Operand::B)
        .peekable();
    op == BoolOperation::Union && kept_b.peek().is_some() && kept_b.all(|(_, s)| s.flip)
}

/// The complex's fragment selections for `op`, or why it cannot serve:
/// `NonManifoldResult` naming the contacts when the selected boundary
/// is non-manifold (unless `split` asks for the split plan, which then
/// comes with the selections), a merge failure carrying the complex
/// artifact when the complex declined.
pub(crate) fn complex_selections(
    input: &ComplexInput<'_>,
    op: BoolOperation,
    split: bool,
) -> Result<(Vec<FragmentSelection>, Option<SplitPlan>), BoolDiagnostics> {
    match classify_with_complex(input, op) {
        Ok(verdict) => {
            let s = &verdict.selection;
            if s.nonmanifold_edges.is_empty() && s.nonmanifold_vertices.is_empty() {
                return Ok((verdict.selection.selections, None));
            }
            let c = &verdict.lift.complex;
            let plan =
                split.then(|| split_plan(c, &verdict.sides, &s.kept_face, &s.selected_shell));
            let declined = match plan {
                Some(Ok(plan)) => return Ok((verdict.selection.selections, Some(plan))),
                Some(Err(decline)) => format!("; split declined: {decline:?}"),
                None => String::new(),
            };
            let mut contacts: Vec<NonManifoldContact> = s
                .nonmanifold_edges
                .iter()
                .map(|e| NonManifoldContact {
                    kind: ContactKind::Edge,
                    location: edge_point(c, e.index()),
                })
                .collect();
            contacts.extend(s.nonmanifold_vertices.iter().map(|v| NonManifoldContact {
                kind: ContactKind::Vertex,
                location: c.vertices[v.index()].position,
            }));
            let message = format!(
                "complex: selected boundary is non-manifold ({} edge(s), {} vertex(es)){declined}",
                s.nonmanifold_edges.len(),
                s.nonmanifold_vertices.len()
            );
            Err(failure(BoolError::NonManifoldResult { contacts }, message))
        }
        Err(decline) => {
            let message = format!("complex declined: {decline:?}");
            if popkern_core::trace::trace_enabled("complex") {
                eprintln!("[complex] {message}");
            }
            let error = match &decline {
                // The cut itself is broken, whoever reads its pieces.
                ComplexDecline::HalfRegisteredRecords { edges, at } => BoolError::HalfCutCurves {
                    curves: edges.len(),
                    at: *at,
                },
                ComplexDecline::Lift(_)
                | ComplexDecline::Invalid(_)
                | ComplexDecline::Radial(_)
                | ComplexDecline::Region(_)
                | ComplexDecline::SameDomainMismatch(_) => BoolError::MergeFailed(
                    MergeFault::Complex(ComplexFault(Box::new(decline.clone()))),
                ),
            };
            Err(failure(error, message))
        }
    }
}

/// The body `rung` selects of the whole operands, for tests that look at
/// one rung alone.
#[cfg(test)]
pub(crate) fn body_of(
    rung: SelectionRung,
    a: &popkern_core::topology::BRep,
    b: &popkern_core::topology::BRep,
    intersection: &crate::intersect::IntersectionResult,
    op: BoolOperation,
    tolerance: &popkern_core::tolerance::Tolerance,
) -> Result<popkern_core::topology::BRep, BoolError> {
    crate::cellular::boolean::cellular_graph_merge(a, b, intersection, op, tolerance, None, rung)
        .map_err(BoolDiagnostics::into_error)
        .and_then(|(body, _)| crate::operation::serve::complete(body))
}
