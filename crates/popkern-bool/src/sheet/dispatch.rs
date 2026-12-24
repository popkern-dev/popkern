//! Sheet-aware boolean dispatcher (§2.3).
//!
//! [`boolean_with_sheets`] is the public entry point for sheet-aware
//! boolean operations. It detects whether each input is a sheet body,
//! classifies the operation via [`crate::sheet::classify_sheet_operation`],
//! and routes to the appropriate sub-operation — producing a closed
//! solid, multiple closed sub-solids, an open shell, or a list of
//! intersection curves depending on the case.

use super::classify::{SheetOperationKind, classify_sheet_operation};
use super::detect::is_sheet_body;
use popkern_core::topology::BRep;

/// Result of a [`boolean_with_sheets`] call.
///
/// Sheet-aware boolean operations can produce several different shapes
/// of result depending on the operation:
///
/// - [`SheetBooleanResult::Solid`] — a closed solid (e.g. solid-solid
///   union, or solid-minus-sheet trim that produced a single piece).
/// - [`SheetBooleanResult::Pieces`] — multiple closed sub-solids
///   (e.g. solid-minus-sheet where the sheet bisects the solid into
///   two or more pieces).
/// - [`SheetBooleanResult::Curves`] — a list of intersection curves
///   (e.g. sheet-sheet intersection produces a 1D wire result).
/// - [`SheetBooleanResult::OpenShell`] — an open shell BRep (e.g.
///   sheet-intersect-solid returns the portion of the sheet inside
///   the solid; the result is itself a sheet body).
/// - [`SheetBooleanResult::Mixed`] — a closed solid paired with an
///   open-shell "appendage" (e.g. solid-union-sheet returns the
///   original solid plus the portion of the sheet that lies outside
///   the solid).
#[derive(Debug)]
pub enum SheetBooleanResult {
    /// A single closed solid result.
    Solid(BRep),
    /// Multiple closed sub-solids (sheet split the solid into pieces).
    Pieces(Vec<BRep>),
    /// A list of intersection curves (no enclosing volume).
    Curves(Vec<popkern_core::geometry::curve_on_surface::CurveOnSurface>),
    /// An open shell BRep result.
    ///
    /// For `SheetSheetUnion` with transversal crossing inputs, both
    /// sheets are imprinted against each other so the intersection
    /// curve becomes a common set of vertices on both sides, then
    /// concatenated and vertex-welded. The result therefore has
    /// shared-vertex topology at every crossing point; edges along
    /// the crossing remain as separate BRep edges sharing endpoints,
    /// which is a valid non-manifold representation in popkern's
    /// 2-half-edge-per-edge model.
    OpenShell(BRep),
    /// A closed solid paired with an open-shell appendage. Used by
    /// `SolidUnionSheet` to return the original solid unchanged plus
    /// the trimmed portion of the sheet that lies outside the solid.
    /// `open_shell` is boxed so this variant does not inflate the
    /// stack size of the whole enum past the single-`BRep` variants.
    Mixed {
        /// The closed-solid portion of the result.
        solid: BRep,
        /// The open-shell portion — typically a trimmed sheet.
        open_shell: Box<BRep>,
    },
}

/// Sheet-aware boolean operation dispatcher (§2.3).
///
/// Inspects whether each input is a sheet body (via [`is_sheet_body`];
/// the core constructors' two-face sheets, a front face closed by its
/// backside, count as the sheet of their front face), classifies the (operation, is_a_sheet, is_b_sheet) tuple via
/// [`classify_sheet_operation`], and routes to the appropriate
/// sub-operation:
///
/// | Kind | Implementation |
/// |---|---|
/// | `SolidSolid` | Delegates to standard [`crate::boolean`]. |
/// | `SheetSheetIntersection` | Calls [`crate::ops::section::section`] and returns the curves. |
/// | `SolidMinusSheet` | The solid's pieces either side of the sheet, by the cell complex (`split`); on a decline, planar sheets take the half-space split and curved ones a single-piece imprint. |
/// | `SheetIntersectSolid` | The sheet's faces inside the solid, by the cell complex; on a decline, imprint then trim to the inside fragments. |
/// | `SheetMinusSolid` | The sheet's faces outside the solid, by the cell complex. |
/// | `SolidUnionSheet` | The solid, with the sheet's faces outside it (cell complex, else imprint and trim). |
/// | Other variants | Returns [`crate::BoolError::OpenShellNotSupported`] (future work). |
///
/// Use this entry point when you need sheet support; the standard
/// `boolean()` rejects sheet inputs upfront so non-sheet callers
/// don't accidentally invoke half-implemented sheet operations.
pub fn boolean_with_sheets(
    op: crate::BoolOperation,
    a: &BRep,
    b: &BRep,
    tol: popkern_core::tolerance::Tolerance,
) -> Result<SheetBooleanResult, crate::BoolError> {
    // The constructors' two-face sheets enter in the one-face form.
    let (a_sheet, b_sheet) = (
        super::complex_route::as_sheet(a),
        super::complex_route::as_sheet(b),
    );
    let (a, b) = (a_sheet.as_ref().unwrap_or(a), b_sheet.as_ref().unwrap_or(b));
    // Solids and sheets (an empty operand goes on to the boolean's own
    // "no faces" finding); a general body or a wire is refused.
    for (operand, body) in [a, b].into_iter().enumerate() {
        if !body.faces.is_empty() {
            crate::kind_gate::require_operand(
                body,
                "sheet boolean",
                operand,
                &[
                    popkern_core::topology::BodyKind::Solid,
                    popkern_core::topology::BodyKind::Sheet,
                ],
            )?;
        }
    }
    let a_is_sheet = is_sheet_body(a);
    let b_is_sheet = is_sheet_body(b);
    let kind = classify_sheet_operation(op, a_is_sheet, b_is_sheet);

    match kind {
        SheetOperationKind::SolidSolid => {
            let result = crate::boolean(op, a.clone(), b.clone(), None)?;
            Ok(SheetBooleanResult::Solid(result))
        }
        SheetOperationKind::SheetSheetIntersection => {
            let section = crate::ops::section::section(a, b)?;
            let curves = section.curves.into_iter().map(|c| c.curve).collect();
            Ok(SheetBooleanResult::Curves(curves))
        }
        SheetOperationKind::SolidMinusSheet
        | SheetOperationKind::SheetIntersectSolid
        | SheetOperationKind::SolidUnionSheet => {
            let (sheet, solid) = if a_is_sheet { (a, b) } else { (b, a) };
            super::ladder::climb(kind, sheet, solid, (a, b), &tol)
        }
        SheetOperationKind::SheetSheetUnion => {
            // §2.3 SheetSheetUnion: combine two open shells into one
            // open shell with shared topology at the crossing curves.
            //
            // The commercial-grade flow (matches commercial kernels' and
            // OpenCascade's sheet union through their general merge
            // pipeline):
            //
            // 1. Imprint each sheet against the other. Both imprint
            //    calls compute the same intersection curves and carve
            //    matching vertices/edges into their respective
            //    targets — so `a_imprinted` and `b_imprinted` now
            //    have coincident vertices at every crossing point.
            //
            // 2. Detect any face-level coincidence (fully shared
            //    regions) on the imprinted pair and drop the
            //    duplicate copies from `b_imprinted`.
            //
            // 3. Structurally concatenate via `combine_breps`.
            //
            // 4. Run `weld_coincident_vertices` so the duplicated
            //    crossing vertices collapse into a single canonical
            //    representative per position. Edges along the
            //    crossing remain as separate BRep edges sharing
            //    endpoints — a valid non-manifold representation in
            //    popkern's 2-half-edge-per-edge model.
            //
            // For the fully-disjoint fast path we still skip imprint
            // entirely and go straight to concat + weld, because
            // imprint on non-crossing inputs is a pure overhead.
            let section = crate::ops::section::section(a, b)?;
            let aabbs_a = crate::intersect::compute_face_aabbs(a);
            let aabbs_b = crate::intersect::compute_face_aabbs(b);
            let bool_tol = crate::tolerance::BoolTolerance::from(tol);
            let coincidence = crate::coincidence::detect::detect_coincidences(
                a, b, &aabbs_a, &aabbs_b, &bool_tol,
            );

            // Decide whether imprint is needed. Disjoint inputs skip
            // imprint; any curve or coincident face is a signal to
            // imprint so the weld has meaningful vertex pairs.
            let needs_imprint = !section.curves.is_empty() || !coincidence.face_overlaps.is_empty();

            let (a_prepared, b_prepared) = if needs_imprint {
                let a_imprint = crate::ops::imprint::imprint(a, b)?;
                let b_imprint = crate::ops::imprint::imprint(b, a)?;
                (a_imprint.imprinted_target, b_imprint.imprinted_target)
            } else {
                (a.clone().as_result(), b.clone().as_result())
            };

            // Collect any coincident `b` face handles so we can drop
            // their duplicates before concatenation. The face handles
            // live on the ORIGINAL `b`, and imprint preserves the
            // existing face handles for faces that weren't split —
            // but a face in a coincident pair that doesn't cross a
            // curve is typically preserved unchanged, so the handles
            // still line up. (Worst case the dedupe is a no-op; the
            // later weld still removes any duplicate vertices.)
            use popkern_math::hash::FastHashSet as HashSet;
            let coincident_b_faces: HashSet<popkern_core::topology::FaceHandle> = coincidence
                .face_overlaps
                .iter()
                .map(|fo| fo.face_b)
                .collect();

            let mut b_ready = b_prepared;
            if !coincident_b_faces.is_empty() {
                super::dedupe::drop_faces_and_prune(&mut b_ready, &coincident_b_faces);
            }

            let steps = [a_prepared.step(), b_ready.step()];
            let mut combined = crate::operation::helpers::combine_breps(a_prepared, b_ready)?;
            for step in &steps {
                combined.follow_history(step);
            }
            // The face kept of a coincident pair is a piece of both.
            for o in &coincidence.face_overlaps {
                if combined.faces.contains_key(o.face_a) {
                    combined.also_piece_of(o.face_a, b.source(o.face_b));
                }
            }
            super::weld::weld_coincident_vertices(&mut combined, &tol);
            super::weld::weld_coincident_edges(&mut combined);
            Ok(SheetBooleanResult::OpenShell(combined))
        }
        SheetOperationKind::SheetMinusSolid => super::ladder::climb(kind, a, b, (a, b), &tol),
        SheetOperationKind::Unsupported => Err(crate::BoolError::OpenShellNotSupported {
            a: a_is_sheet,
            b: b_is_sheet,
        }),
    }
}
