//! Trim a sheet body to the portion lying on one side of a solid (§6.x).
//!
//! Used by [`crate::sheet::boolean_with_sheets`] to implement the two
//! operations that cut a sheet against a solid: `SheetIntersectSolid`
//! keeps the inside fragments, while `SolidUnionSheet` keeps the
//! outside fragments as an open-shell appendage.

use crate::error::BoolError;
use popkern_core::topology::BRep;

/// Which half of the sheet to keep when trimming against a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum KeepSide {
    /// Keep the portion of the sheet inside the solid.
    Inside,
    /// Keep the portion of the sheet outside the solid.
    Outside,
}

/// Trim a sheet body to the portion on the requested side of `solid`.
///
/// Walks every face of the (already-imprinted) sheet, takes a point
/// inside it, and tests it via point-in-solid against the solid. Faces whose classification does not match `keep` are
/// removed from the sheet via slotmap delete; orphaned edges and
/// vertices are pruned afterwards.
///
/// The result is an open-shell BRep — possibly with multiple
/// disconnected components — containing only the surviving fragments.
/// This is the §6.x boundary-relative classification path: instead
/// of asking "what's the volume of the result", we ask "which
/// pieces of the sheet survived the cut".
///
/// # Errors
///
/// [`BoolError::MembershipUndecided`] where nothing says whether the solid
/// holds a piece.
pub(super) fn trim_sheet(
    mut sheet: BRep,
    solid: &BRep,
    _tolerance: &popkern_core::tolerance::Tolerance,
    keep: KeepSide,
) -> Result<BRep, BoolError> {
    use crate::error::PointClassification;
    use crate::point_in_solid;
    use popkern_core::topology::FaceHandle;
    use popkern_math::hash::FastHashSet as HashSet;

    let solid_aabbs = crate::intersect::compute_face_aabbs(solid);

    // Classify every sheet face as inside / outside / on and collect the
    // ones to remove.
    let mut faces_to_remove: HashSet<FaceHandle> = HashSet::default();
    for fh in sheet.faces.keys() {
        // At a point inside the piece: the middle of its corners may lie
        // in a hole of it, off a curved one, or on a round one's rim.
        let point =
            crate::operation::contact::face_interior_point(&sheet, fh).ok_or_else(|| {
                BoolError::MergeFailed {
                    stage: "Classification".to_string(),
                    reason: format!("sheet piece {fh:?} has no point inside it"),
                }
            })?;
        let classification = point_in_solid(&point, solid, &solid_aabbs)
            .or_decline(|reason| BoolError::MembershipUndecided { point, reason })?;
        let discard = match keep {
            KeepSide::Inside => matches!(classification, PointClassification::Outside),
            KeepSide::Outside => matches!(
                classification,
                PointClassification::Inside | PointClassification::OnBoundary
            ),
        };
        if discard {
            faces_to_remove.insert(fh);
        }
    }

    super::dedupe::drop_faces_and_prune(&mut sheet, &faces_to_remove);
    Ok(sheet)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A holed piece around a post: its corners' middle lies in the post,
    /// so the piece was read inside it and dropped.
    #[test]
    fn a_holed_piece_is_read_at_a_point_of_its_own() {
        use popkern_core::geometry::{Point3, Vec3};
        let square =
            |r: f64| [(-r, -r), (r, -r), (r, r), (-r, r)].map(|(x, y)| Point3::new(x, y, -1.0));
        let post = BRep::prism(&square(0.25), Vec3::Z, 2.0).unwrap();
        let quad = BRep::sheet_quad(-1.0, 1.0, -1.0, 1.0, 0.0).unwrap();
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let cut = crate::sheet::boolean_with_sheets(
            crate::BoolOperation::Subtraction,
            &quad,
            &post,
            tolerance,
        );
        let Ok(crate::sheet::SheetBooleanResult::OpenShell(ring)) = cut else {
            panic!("{cut:?}");
        };
        assert!(ring.faces.values().all(|f| f.inner_loops.len() == 1));
        let kept = |keep| {
            trim_sheet(ring.clone(), &post, &tolerance, keep)
                .unwrap()
                .faces
                .len()
        };
        assert_eq!((kept(KeepSide::Outside), kept(KeepSide::Inside)), (1, 0));
    }

    /// A sheet inside a solid whose faces do not close: undecided used to
    /// read "on the boundary", so one side kept the sheet and the other
    /// dropped it.
    #[test]
    fn a_sheet_whose_side_nothing_tells_declines() {
        let solid = crate::classify::disputed::tests::cube_missing_a_side();
        let sheet = BRep::sheet_quad(0.4, 0.6, 0.4, 0.6, 0.5).unwrap();
        for keep in [KeepSide::Inside, KeepSide::Outside] {
            let tolerance = popkern_core::tolerance::Tolerance::default();
            let trimmed = trim_sheet(sheet.clone(), &solid, &tolerance, keep);
            assert!(
                matches!(trimmed, Err(BoolError::MembershipUndecided { .. })),
                "{keep:?}: {trimmed:?}"
            );
        }
    }
}
