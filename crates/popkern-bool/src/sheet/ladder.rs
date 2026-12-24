//! The ways of combining a solid and a sheet, best first.
//!
//! Every operation asks the cell complex first (`complex_route`). Where it
//! declines, a solid cut by a planar sheet is split along the sheet's
//! plane, and any other operation imprints the sheet's curves and keeps
//! the fragments on the side it wants.

use popkern_core::attempt::Climb;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::classify::SheetOperationKind;
use super::detect::{is_approximately_planar_sheet, is_planar_sheet};
use super::dispatch::SheetBooleanResult;
use super::split::split_solid_by_plane;
use super::trim::{KeepSide, trim_sheet};
use crate::decision::BoolDecision;
use crate::error::BoolError;

popkern_core::ladder! {
    /// How a solid and a sheet are combined.
    pub(crate) enum SheetRung: "sheet boolean" {
        /// The cell complex, the sheet a lamina in it.
        Complex => "cell complex",
        /// The solid split by the plane the sheet lies on.
        ExactPlane => "split along the sheet's plane",
        /// The solid split by the plane a nearly flat sheet lies close to
        /// ([`PLANARITY_BUDGET`]): an approximate shape, reported.
        NearPlane => "split along the plane nearest a nearly flat sheet",
        /// The curves imprinted: for a cut, on the solid, which stays
        /// whole; else on the sheet, whose fragments on the other side are
        /// removed.
        Imprint => "imprint and trim",
    }
}

/// How far, in linear tolerances, a sheet's vertices may lie off its best
/// plane for the plane to stand in for it: a slight bow or a
/// triangulation's noise. A sheet further off is imprinted, so a curved
/// cut is never quietly served flat.
const PLANARITY_BUDGET: f64 = 1.0e3;

impl SheetRung {
    /// The rungs `kind` has. A sheet less a solid has the complex alone.
    fn order(kind: SheetOperationKind) -> &'static [Self] {
        match kind {
            SheetOperationKind::SolidMinusSheet => &Self::ALL,
            SheetOperationKind::SheetIntersectSolid | SheetOperationKind::SolidUnionSheet => {
                &[Self::Complex, Self::Imprint]
            }
            SheetOperationKind::SheetMinusSolid => &[Self::Complex],
            SheetOperationKind::SolidSolid
            | SheetOperationKind::SheetSheetIntersection
            | SheetOperationKind::SheetSheetUnion
            | SheetOperationKind::Unsupported => &[],
        }
    }
}

/// `kind` of `solid` and `sheet`; `operands` are the two in the caller's
/// order.
pub(super) fn climb(
    kind: SheetOperationKind,
    sheet: &BRep,
    solid: &BRep,
    operands: (&BRep, &BRep),
    tolerance: &Tolerance,
) -> Result<SheetBooleanResult, BoolError> {
    let order = SheetRung::order(kind);
    let mut climb = Climb::new(order);
    let mut declined: Option<BoolError> = None;
    while let Some(rung) = climb.next_rung() {
        match rung {
            SheetRung::Complex => match by_complex(kind, sheet, solid, tolerance) {
                Ok(Some(result)) => {
                    climb.served();
                    return Ok(result);
                }
                Ok(None) => climb.declined("the complex kept no piece of the solid"),
                Err(e) if matches!(e, BoolError::Cancelled) || order.len() == 1 => {
                    return climb.settle(Err(e));
                }
                Err(e) => {
                    climb.fell_back(BoolDecision::PartitionFallbackSheet {
                        kind,
                        declined: e.clone(),
                    });
                    declined = Some(e);
                }
            },
            SheetRung::ExactPlane => {
                let Some(plane) = is_planar_sheet(sheet) else {
                    climb.skipped("the sheet is not planar");
                    continue;
                };
                return climb.settle(halves(solid, plane, sheet, operands));
            }
            SheetRung::NearPlane => {
                let budget = tolerance.linear() * PLANARITY_BUDGET;
                let Some(plane) = is_approximately_planar_sheet(sheet, budget) else {
                    climb.skipped("the sheet is curved");
                    continue;
                };
                let halves = halves(solid, plane, sheet, operands);
                if halves.is_ok() {
                    popkern_core::decision::emit(BoolDecision::SheetFlattened {
                        deviation: off_plane(sheet, plane),
                    });
                }
                return climb.settle(halves);
            }
            SheetRung::Imprint => {
                return climb.settle(by_imprint(kind, sheet, solid, operands, tolerance));
            }
        }
    }
    Err(declined.unwrap_or_else(|| climb.exhausted().into()))
}

/// The complex's answer; `None` when a cut kept no piece.
fn by_complex(
    kind: SheetOperationKind,
    sheet: &BRep,
    solid: &BRep,
    tolerance: &Tolerance,
) -> Result<Option<SheetBooleanResult>, BoolError> {
    use super::complex_route::{sheet_part, solid_pieces};
    Ok(match kind {
        SheetOperationKind::SolidMinusSheet => pieces(solid_pieces(solid, sheet, *tolerance)?),
        SheetOperationKind::SheetIntersectSolid => Some(SheetBooleanResult::OpenShell(sheet_part(
            sheet, solid, true,
        )?)),
        SheetOperationKind::SolidUnionSheet => {
            Some(with_appendage(solid, sheet_part(sheet, solid, false)?))
        }
        SheetOperationKind::SheetMinusSolid => Some(SheetBooleanResult::OpenShell(sheet_part(
            sheet, solid, false,
        )?)),
        SheetOperationKind::SolidSolid
        | SheetOperationKind::SheetSheetIntersection
        | SheetOperationKind::SheetSheetUnion
        | SheetOperationKind::Unsupported => return Err(not_one_sheet(kind)),
    })
}

/// `solid`'s halves either side of `plane`.
fn halves(
    solid: &BRep,
    (origin, normal): (Point3, Vec3),
    sheet: &BRep,
    (a, b): (&BRep, &BRep),
) -> Result<SheetBooleanResult, BoolError> {
    pieces(split_solid_by_plane(solid, origin, normal)?).ok_or_else(|| {
        BoolError::OpenShellNotSupported {
            a: std::ptr::eq(a, sheet),
            b: std::ptr::eq(b, sheet),
        }
    })
}

/// The imprint of the curves the operands meet in, trimmed to the side
/// `kind` keeps.
fn by_imprint(
    kind: SheetOperationKind,
    sheet: &BRep,
    solid: &BRep,
    (a, b): (&BRep, &BRep),
    tolerance: &Tolerance,
) -> Result<SheetBooleanResult, BoolError> {
    let trimmed = |side| {
        let imprint = crate::ops::imprint::imprint(sheet, solid)?;
        trim_sheet(imprint.imprinted_target, solid, tolerance, side)
    };
    match kind {
        SheetOperationKind::SolidMinusSheet => Ok(SheetBooleanResult::Solid(
            crate::ops::imprint::imprint(a, b)?.imprinted_target,
        )),
        SheetOperationKind::SolidUnionSheet => {
            Ok(with_appendage(solid, trimmed(KeepSide::Outside)?))
        }
        SheetOperationKind::SheetIntersectSolid => {
            Ok(SheetBooleanResult::OpenShell(trimmed(KeepSide::Inside)?))
        }
        SheetOperationKind::SheetMinusSolid => {
            Ok(SheetBooleanResult::OpenShell(trimmed(KeepSide::Outside)?))
        }
        SheetOperationKind::SolidSolid
        | SheetOperationKind::SheetSheetIntersection
        | SheetOperationKind::SheetSheetUnion
        | SheetOperationKind::Unsupported => Err(not_one_sheet(kind)),
    }
}

/// `kind` is not of one sheet and one solid: its ladder has no rung.
fn not_one_sheet(kind: SheetOperationKind) -> BoolError {
    let sheets = match kind {
        SheetOperationKind::SolidSolid => false,
        SheetOperationKind::SolidMinusSheet
        | SheetOperationKind::SheetIntersectSolid
        | SheetOperationKind::SheetMinusSolid
        | SheetOperationKind::SolidUnionSheet
        | SheetOperationKind::SheetSheetIntersection
        | SheetOperationKind::SheetSheetUnion
        | SheetOperationKind::Unsupported => true,
    };
    BoolError::OpenShellNotSupported {
        a: sheets,
        b: sheets,
    }
}

fn with_appendage(solid: &BRep, outside: BRep) -> SheetBooleanResult {
    SheetBooleanResult::Mixed {
        solid: solid.clone().as_result(),
        open_shell: Box::new(outside),
    }
}

/// A cut's pieces as its result; `None` for no piece.
fn pieces(mut pieces: Vec<BRep>) -> Option<SheetBooleanResult> {
    if pieces.len() > 1 {
        return Some(SheetBooleanResult::Pieces(pieces));
    }
    pieces.pop().map(SheetBooleanResult::Solid)
}

/// How far `sheet`'s vertices lie off `plane` at most.
fn off_plane(sheet: &BRep, (origin, normal): (Point3, Vec3)) -> f64 {
    sheet
        .vertices
        .values()
        .map(|v| (v.position - origin).dot(&normal).abs())
        .fold(0.0, f64::max)
}
